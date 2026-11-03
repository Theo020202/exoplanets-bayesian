#!/usr/bin/env python3
"""Retrieve Wolfgang et al. (2016) Table 2 from the original arXiv v2 source.

This is a source-data extraction utility, not a replacement for the team's
observational pipeline. It uses only Python's standard library.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import math
from pathlib import Path
import re
import tarfile
import urllib.request
from datetime import date

SOURCE_URL = "https://arxiv.org/src/1504.07557v2"
PAPER_URL = "https://arxiv.org/abs/1504.07557v2"
ARCHIVE_SHA256 = "97ea7f94407a1e3f5826392e3b37736f33a0538c17a508a0b32620fb0ae55d60"
MEMBER = "MRpdf_accepted.tex"
NUMERIC_FIELDS = ("period_days", "m_obs", "m_err", "r_obs", "r_err")


def sha256(data: bytes) -> str:
    return hashlib.sha256(data).hexdigest()


def dump_json(path: Path, value: object) -> None:
    path.write_text(json.dumps(value, indent=2, ensure_ascii=False,
                               allow_nan=False) + "\n", encoding="utf-8")


def parse_number(value: str) -> float | None:
    if value == "---":
        return None
    if not re.fullmatch(r"-?\d+(?:\.\d+)?", value):
        raise ValueError(f"Unexpected numeric source field: {value!r}")
    number = float(value)
    if not math.isfinite(number):
        raise ValueError(f"Non-finite source field: {value!r}")
    return number


def extract_rows(archive_path: Path) -> tuple[list[dict], bytes, str]:
    content = archive_path.read_bytes()
    if sha256(content) != ARCHIVE_SHA256:
        raise ValueError("Source archive differs from the verified arXiv v2 archive. "
                         "Inspect the version before using it; no data was guessed.")
    # Read one known member without extracting filesystem paths from the archive.
    with tarfile.open(archive_path, "r:gz") as archive:
        member_file = archive.extractfile(MEMBER)
        if member_file is None:
            raise ValueError(f"Missing source member: {MEMBER}")
        tex_bytes = member_file.read()
    tex = tex_bytes.decode("utf-8")
    caption = "\\tablecaption{Masses and Radii of Small Planets"
    caption_start = tex.index(caption)
    start = tex.index("\\startdata", caption_start) + len("\\startdata")
    end = tex.index("\\enddata", start)
    original_row_block = tex[start:end]
    rows = []
    for raw_row in original_row_block.split("\\\\"):
        # \phantom{0} creates visual padding in TeX; it contributes no digits.
        cleaned = re.sub(r"\\phantom\{[^}]*\}", "", raw_row).strip()
        if not cleaned:
            continue
        fields = [field.strip() for field in cleaned.split("&")]
        if len(fields) != 9:
            raise ValueError(f"Expected nine source columns, got {len(fields)}")
        name, period, mass, mass_error, radius, radius_error, first_ref, mr_ref, note = fields
        if note and not re.fullmatch(r"[0-6](?:\s*,\s*[0-6])*", note):
            raise ValueError(f"Unrecognised original note format for {name}: {note!r}")
        codes = [int(code.strip()) for code in note.split(",")] if note else []
        values = [parse_number(v) for v in (period, mass, mass_error, radius, radius_error)]
        row = {"source_row": len(rows) + 1, "name": name,
               **dict(zip(NUMERIC_FIELDS, values)),
               "first_reference": first_ref, "mass_radius_reference": mr_ref,
               "note_text": note, "note_codes": codes}
        rows.append(row)
    names = [row["name"] for row in rows]
    if len(names) != len(set(names)):
        raise ValueError("Duplicate planet names in the original source table")
    return rows, tex_bytes, original_row_block


def select_and_audit(rows: list[dict]) -> tuple[list[dict], list[dict]]:
    selected, audit = [], []
    for row in rows:
        reasons = []
        codes = set(row["note_codes"])
        if 0 not in codes:
            reasons.append("not_baseline_rv")
        if row["r_obs"] is None or not 1.0 <= row["r_obs"] <= 4.0:
            reasons.append("observed_radius_outside_inclusive_1_to_4")
        upper_limit_codes = sorted(codes & {4, 5, 6})
        if upper_limit_codes:
            reasons.append("upper_limit_only_notes_" + "_".join(map(str, upper_limit_codes)))
        if any(row[k] is None for k in ("m_obs", "m_err", "r_obs", "r_err")):
            reasons.append("missing_measurement_or_uncertainty")
        if any(row[k] is not None and row[k] <= 0 for k in ("m_err", "r_err")):
            reasons.append("nonpositive_uncertainty")
        if not reasons:
            selected.append(dict(row))
        audit.append({**row, "included": not reasons, "exclusion_reasons": reasons})
    return selected, audit


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--archive", type=Path, help="Existing unchanged arXiv v2 source archive")
    parser.add_argument("--output-dir", type=Path, default=Path("."))
    parser.add_argument("--access-date", default=date.today().isoformat())
    args = parser.parse_args()
    args.output_dir.mkdir(parents=True, exist_ok=True)
    archive_path = args.archive
    if archive_path is None:
        source_dir = args.output_dir / "original_source"
        source_dir.mkdir(exist_ok=True)
        archive_path = source_dir / "1504.07557v2.tar.gz"
        if not archive_path.exists():
            with urllib.request.urlopen(SOURCE_URL, timeout=40) as response:
                archive_path.write_bytes(response.read())
    rows, tex_bytes, raw_rows = extract_rows(archive_path)
    selected, audit = select_and_audit(rows)
    units = {"period_days": "day", "m_obs": "Earth mass", "m_err": "Earth mass",
             "r_obs": "Earth radius", "r_err": "Earth radius"}
    schema_notes = {
        "m_obs": "Observed estimate, possibly zero or negative; null denotes --- in the source.",
        "m_err": "Ordinary 1-sigma error except where notes 4/5/6 identify an upper bound.",
        "r_err": "Reported radius measurement uncertainty.",
        "references": "Author-year strings retained directly from the paper table; not CDS numeric reference IDs.",
    }
    dump_json(args.output_dir / "table2_arxiv_all_rows.json",
              {"schema_version": 1, "source": PAPER_URL, "units": units,
               "column_notes": schema_notes, "rows": rows})
    dump_json(args.output_dir / "independent_selection_audit.json", audit)
    dump_json(args.output_dir / "independent_selected_sample.json", selected)
    (args.output_dir / "table2_original_rows.tex").write_bytes(raw_rows.encode("utf-8"))
    baseline = [r for r in rows if 0 in r["note_codes"]]
    in_range = [r for r in baseline if r["r_obs"] is not None and 1 <= r["r_obs"] <= 4]
    negative = [r for r in selected if r["m_obs"] < 0]
    summary = {
        "source_table_rows": len(rows), "baseline_rv_rows": len(baseline),
        "baseline_and_inclusive_radius_range": len(in_range),
        "upper_limit_rows_in_that_range": sum(bool(set(r["note_codes"]) & {4, 5, 6}) for r in in_range),
        "selected_rows": len(selected), "proposal_expected_count": 42,
        "matches_proposal_count": len(selected) == 42,
        "negative_mass_rows": [{k: r[k] for k in ("name", "m_obs", "m_err")} for r in negative],
        "zero_mass_rows": [r["name"] for r in selected if r["m_obs"] == 0],
        "radius_boundary_rows": [{"name": r["name"], "r_obs": r["r_obs"], "included": r["included"]}
                                 for r in audit if r["r_obs"] in (1.0, 4.0)],
        "scope": "Independent extraction and selection from arXiv v2 Table 2. The user's local pipeline and CDS files have not been verified here."
    }
    dump_json(args.output_dir / "independent_count_check.json", summary)
    output_hashes = {p.name: sha256(p.read_bytes()) for p in sorted(args.output_dir.iterdir())
                     if p.is_file() and p.name in {
                         "table2_arxiv_all_rows.json", "independent_selection_audit.json",
                         "independent_selected_sample.json", "table2_original_rows.tex",
                         "independent_count_check.json"}}
    dump_json(args.output_dir / "SOURCE.json", {
        "paper": "Wolfgang, Rogers & Ford (2016), ApJ 825, 19",
        "doi": "10.3847/0004-637X/825/1/19", "arxiv_version": "1504.07557v2",
        "source_url": SOURCE_URL, "paper_url": PAPER_URL, "access_date": args.access_date,
        "source_archive_sha256": ARCHIVE_SHA256, "source_member": MEMBER,
        "source_member_sha256": sha256(tex_bytes),
        "extraction_script_sha256": sha256(Path(__file__).read_bytes()),
        "method": "Programmatic extraction of the original Table 2 row block; removal of TeX phantom padding; numeric parsing; original order and author-year references retained.",
        "source_archive_included_in_handover": False,
        "cds_files_downloaded": False,
        "not_cds_original_files": "No file here is represented as the original CDS ReadMe, table2.dat or refs.dat.",
        "output_sha256": output_hashes,
    })
    print(json.dumps(summary, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
