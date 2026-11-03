"""Loading and selecting the planet sample.

Observational data preparation for the Wolfgang, Rogers & Ford (2016) sample.

Two input routes give the same parsed table (see :func:`read_table2` and
:func:`read_arxiv_table2`), so selection, validation and audit are shared:

* **arXiv route (used for the current outputs)**: Table 2 extracted
  programmatically from the paper's original arXiv v2 source
  (https://arxiv.org/src/1504.07557v2, member ``MRpdf_accepted.tex``), stored
  unchanged in ``data/raw/arxiv_wolfgang2016/`` with its ``SOURCE.json``.
* **CDS route (not yet usable: downloads failed)**: VizieR catalogue
  J/ApJ/825/19, files ``ReadMe``, ``table2.dat`` and ``refs.dat``.

The fixed-width layout of ``table2.dat`` below was taken from the official
catalogue documentation,
https://cdsarc.cds.unistra.fr/viz-bin/ReadMe/J/ApJ/825/19?format=html&tex=true
(read through a web reader; the original ReadMe file has not yet been
downloaded). When the real ``ReadMe`` is present, :func:`check_readme_layout`
cross-checks this layout against it and the pipeline stops on any mismatch.

Measurements are kept in linear Earth units exactly as reported: negative and
zero mass estimates are retained, nothing is clipped or log-transformed.

Typical use by teammates::

    from exoplanets_bayesian.data import load_sample
    df = load_sample()          # data/processed/planet_sample.csv, validated
    m, m_err = df["m_obs"].to_numpy(), df["m_err"].to_numpy()
    r, r_err = df["r_obs"].to_numpy(), df["r_err"].to_numpy()
"""

from __future__ import annotations

import hashlib
import json
import math
import re
import urllib.request
import warnings
from datetime import datetime, timezone
from pathlib import Path
from typing import Iterable, Mapping

import numpy as np
import pandas as pd

# --------------------------------------------------------------------------
# Paths and catalogue constants
# --------------------------------------------------------------------------

PROJECT_ROOT = Path(__file__).resolve().parents[2]
RAW_DIR = PROJECT_ROOT / "data" / "raw"
PROCESSED_DIR = PROJECT_ROOT / "data" / "processed"
SAMPLE_PATH = PROCESSED_DIR / "planet_sample.csv"
AUDIT_PATH = PROCESSED_DIR / "selection_audit.csv"
PROVENANCE_FILE = "PROVENANCE.json"

ARXIV_DIR = RAW_DIR / "arxiv_wolfgang2016"
ARXIV_TABLE = "table2_arxiv_all_rows.json"
# arXiv JSON field -> label used by the parsed table (CDS ReadMe labels)
ARXIV_FIELDS = {
    "name": "Name",
    "period_days": "Period",
    "m_obs": "Mobs",
    "m_err": "e_Mobs",
    "r_obs": "Robs",
    "r_err": "e_Robs",
    "first_reference": "1Ref",
    "mass_radius_reference": "MRRef",
    "note_text": "Note",
}

CATALOGUE_ID = "J/ApJ/825/19"
RAW_FILES = ("ReadMe", "table2.dat", "refs.dat")
# Tried in order. The CDS FTP-over-HTTPS path is the canonical location; the
# Harvard VizieR mirror is a fallback (its path follows the standard mirror
# layout but has not yet been confirmed to serve this catalogue).
MIRRORS = (
    "https://cdsarc.cds.unistra.fr/ftp/J/ApJ/825/19/",
    "https://vizier.cfa.harvard.edu/ftp/cats/J/ApJ/825/19/",
)

# table2.dat byte layout: (label, first byte, last byte), one-based inclusive,
# as documented in the catalogue ReadMe.
TABLE2_LAYOUT = (
    ("Name", 1, 12),
    ("Period", 14, 20),
    ("Mobs", 22, 26),
    ("e_Mobs", 28, 32),
    ("Robs", 34, 38),
    ("e_Robs", 40, 44),
    ("1Ref", 46, 50),
    ("MRRef", 52, 56),
    ("Note", 58, 60),
)
NUMERIC_LABELS = ("Period", "Mobs", "e_Mobs", "Robs", "e_Robs")

# Selection constants from the project proposal.
BASELINE_NOTE = 0  # note 0 = RV baseline sample (catalogue documentation)
RADIUS_MIN = 1.0  # R_earth, inclusive
RADIUS_MAX = 4.0  # R_earth, inclusive

# Notes 4, 5 and 6 concern upper-limit information. Meanings as given in the
# official CDS ReadMe page (read through a web reader) and confirmed against
# the Table 2 notes in the paper's arXiv v2 TeX source:
UPPER_LIMIT_NOTE_MEANING = {
    4: "e_Mobs contains a 2-sigma upper limit, not a measurement standard deviation",
    5: "how the upper limit was obtained: only a 1-sigma upper limit was reported; authors set a 2-sigma limit",
    6: "how the upper limit was obtained: 2-sigma limit interpolated from reported 1- and 3-sigma limits",
}
UPPER_LIMIT_NOTES = tuple(UPPER_LIMIT_NOTE_MEANING)
# Treatment per note. Allowed values:
#   "exclude"    - upper-limit-only mass: exclude the row (values kept in audit)
#   "keep"       - note is informational; the measurement is usable
#   "unresolved" - meaning not verified: keep out of the sample and flag
# All three are excluded, as agreed for the project sample (proposal: "exclude
# entries with only upper limits"). The bounds are never converted into
# ordinary measurement errors.
UPPER_LIMIT_POLICY: dict[int, str] = {4: "exclude", 5: "exclude", 6: "exclude"}

# Columns of planet_sample.csv, in order, with units.
SAMPLE_COLUMNS = {
    "source_row": "1-based row position in the source table (arXiv Table 2 row; table2.dat line on the CDS route)",
    "name": "planet name as given in the catalogue",
    "m_obs": "observed mass [M_earth], as reported (may be <= 0)",
    "m_err": "reported 1-sigma mass uncertainty [M_earth], > 0",
    "r_obs": "observed radius [R_earth]",
    "r_err": "reported 1-sigma radius uncertainty [R_earth], > 0",
    "note_raw": "Note field exactly as in table2.dat",
    "note_codes": "parsed note codes, ';'-separated",
    "ref_1": "first reference: author-year string (arXiv route) or 1Ref code (CDS route)",
    "ref_mr": "mass, radius reference: author-year string (arXiv) or MRRef code (CDS)",
    "ref_1_text": "refs.dat entry for ref_1 (CDS route only; empty otherwise)",
    "ref_mr_text": "refs.dat entry for ref_mr (CDS route only; empty otherwise)",
}


class RawDataUnavailable(RuntimeError):
    """Raised when original catalogue files are missing and cannot be fetched."""


# --------------------------------------------------------------------------
# Raw files and provenance
# --------------------------------------------------------------------------


def sha256_of(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for chunk in iter(lambda: f.read(1 << 16), b""):
            h.update(chunk)
    return h.hexdigest()


def _read_provenance(raw_dir: Path) -> dict:
    p = raw_dir / PROVENANCE_FILE
    return json.loads(p.read_text()) if p.exists() else {}


def _write_provenance(raw_dir: Path, prov: dict) -> None:
    (raw_dir / PROVENANCE_FILE).write_text(json.dumps(prov, indent=2, sort_keys=True) + "\n")


def _download(url: str, dest: Path, timeout: float) -> None:
    tmp = dest.with_suffix(dest.suffix + ".part")
    try:
        with urllib.request.urlopen(url, timeout=timeout) as resp, open(tmp, "wb") as out:
            out.write(resp.read())
        tmp.replace(dest)
    finally:
        tmp.unlink(missing_ok=True)


def ensure_raw_files(
    raw_dir: Path = RAW_DIR,
    *,
    refresh: bool = False,
    offline: bool = False,
    timeout: float = 20.0,
    mirrors: Iterable[str] = MIRRORS,
) -> dict:
    """Make sure the original catalogue files exist in ``raw_dir``.

    Existing files are reused and never modified, unless ``refresh`` is set.
    Missing files are downloaded (one bounded attempt per mirror) unless
    ``offline``. Files placed there by hand are accepted and recorded in
    PROVENANCE.json as "manually supplied". Previously recorded checksums are
    verified, so an accidentally edited raw file is detected.

    Returns the provenance mapping. Raises :class:`RawDataUnavailable` if any
    file is still missing, and ``ValueError`` on a checksum mismatch.
    """
    raw_dir = Path(raw_dir)
    raw_dir.mkdir(parents=True, exist_ok=True)
    prov = _read_provenance(raw_dir)
    errors: dict[str, list[str]] = {}

    for fname in RAW_FILES:
        dest = raw_dir / fname
        if dest.exists() and not refresh:
            continue
        if offline:
            continue
        for base in mirrors:
            url = base + fname
            try:
                _download(url, dest, timeout)
            except Exception as exc:  # network errors of any kind
                errors.setdefault(fname, []).append(f"{url}: {exc}")
                continue
            prov[fname] = {
                "source_url": url,
                "retrieved_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "sha256": sha256_of(dest),
                "bytes": dest.stat().st_size,
            }
            break

    missing = [f for f in RAW_FILES if not (raw_dir / f).exists()]
    if missing:
        lines = [
            f"Original catalogue files missing from {raw_dir}: {', '.join(missing)}.",
            f"They are part of VizieR catalogue {CATALOGUE_ID} (Wolfgang, Rogers & Ford 2016).",
            "Either rerun later when the server is reachable, or download them by hand from",
            f"  {MIRRORS[0]}",
            f"(catalogue page: https://cdsarc.cds.unistra.fr/viz-bin/cat/{CATALOGUE_ID})",
            f"and save them unchanged as {', '.join(str(raw_dir / f) for f in missing)}.",
        ]
        for fname, errs in errors.items():
            lines.append(f"Download attempts for {fname}:")
            lines.extend(f"  - {e}" for e in errs)
        raise RawDataUnavailable("\n".join(lines))

    for fname in RAW_FILES:
        path = raw_dir / fname
        digest = sha256_of(path)
        if fname not in prov:
            prov[fname] = {
                "source_url": "manually supplied (record the URL it was downloaded from)",
                "retrieved_utc": "unknown",
                "registered_utc": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
                "sha256": digest,
                "bytes": path.stat().st_size,
            }
        elif prov[fname]["sha256"] != digest:
            raise ValueError(
                f"{path} differs from the checksum recorded in {PROVENANCE_FILE}. Raw files must "
                "stay unchanged; restore the original or rerun with --refresh."
            )
    _write_provenance(raw_dir, prov)
    return prov


# --------------------------------------------------------------------------
# Parsing
# --------------------------------------------------------------------------


def check_readme_layout(readme_path: Path) -> list[str]:
    """Compare :data:`TABLE2_LAYOUT` with the byte-by-byte description in ReadMe.

    Returns a list of discrepancies (empty when the layout matches).
    """
    text = Path(readme_path).read_text(errors="replace")
    header = re.search(r"Byte-by-byte Description of file:[^\n]*table2\.dat[^\n]*\n", text)
    if not header:
        return ["ReadMe has no byte-by-byte description of table2.dat"]
    # The section runs until the next file description or the notes.
    section = text[header.end() :]
    stop = re.search(r"^(Byte-by-byte Description of file|Note \()", section, re.M)
    section = section[: stop.start()] if stop else section

    found: dict[str, tuple[int, int]] = {}
    for line in section.splitlines():
        fm = re.match(r"^\s*(\d+)\s*(?:-\s*(\d+))?\s+[AIFE]\d+(?:\.\d+)?\s+\S+\s+(\S+)", line)
        if fm:
            first = int(fm.group(1))
            last = int(fm.group(2) or first)
            found[fm.group(3)] = (first, last)

    problems = []
    for label, first, last in TABLE2_LAYOUT:
        if label not in found:
            problems.append(f"label {label!r} not found in ReadMe")
        elif found[label] != (first, last):
            problems.append(f"{label}: code uses bytes {first}-{last}, ReadMe says {found[label][0]}-{found[label][1]}")
    return problems


def parse_note_codes(note: str | float | None) -> tuple[int, ...]:
    """Parse a Note field into individual integer codes.

    Codes may be separated by commas, semicolons or spaces ("0,4", "0 4").
    A run of digits without separators ("04") is read as single-digit codes,
    because the documented codes are single digits. Any other character raises
    ``ValueError``. A blank field gives an empty tuple.
    """
    if note is None or (isinstance(note, float) and math.isnan(note)):
        return ()
    codes: list[int] = []
    for token in re.split(r"[,;\s]+", str(note).strip()):
        if not token:
            continue
        if not token.isdigit():
            raise ValueError(f"unexpected character in note field {note!r}")
        codes.extend(int(ch) for ch in token)
    return tuple(codes)


def _parse_float(text: str) -> float:
    text = text.strip()
    return float(text) if text else math.nan


def read_table2(path: Path) -> pd.DataFrame:
    """Read table2.dat into a DataFrame with one row per non-blank line.

    Columns: ``source_row``, the ReadMe labels (numeric ones as floats, blank
    fields as NaN, the rest as stripped strings), and ``parse_issues``
    describing any field that could not be read.
    """
    records = []
    with open(path, encoding="ascii", errors="replace") as f:
        for lineno, line in enumerate(f, start=1):
            line = line.rstrip("\n\r")
            if not line.strip():
                continue
            line = line.ljust(TABLE2_LAYOUT[-1][2])
            rec: dict = {"source_row": lineno}
            issues = []
            for label, first, last in TABLE2_LAYOUT:
                raw = line[first - 1 : last]
                if label in NUMERIC_LABELS:
                    try:
                        rec[label] = _parse_float(raw)
                    except ValueError:
                        rec[label] = math.nan
                        issues.append(f"{label}={raw.strip()!r} not numeric")
                else:
                    rec[label] = raw.strip()
            rec["parse_issues"] = "; ".join(issues)
            records.append(rec)
    return pd.DataFrame.from_records(records)


def verify_arxiv_package(package_dir: Path = ARXIV_DIR) -> dict:
    """Check the arXiv package against the file hashes in its SOURCE.json.

    SOURCE.json lists SHA-256 values for six packaged files: the five data
    files under ``output_sha256`` and ``extract_table2.py``
    (``extraction_script_sha256``); exactly these are checked here.
    SOURCE.json itself carries no hash. The archive and TeX-member hashes in
    SOURCE.json refer to files
    not in the package and are checked only by rerunning extract_table2.py.

    Returns the parsed SOURCE.json. Raises :class:`RawDataUnavailable` if the
    package is missing and ``ValueError`` if a covered file was changed.
    """
    package_dir = Path(package_dir)
    source_file = package_dir / "SOURCE.json"
    if not source_file.exists():
        raise RawDataUnavailable(
            f"arXiv Table 2 package not found: {source_file} is missing.\n"
            f"Restore, unchanged, in {package_dir}: SOURCE.json, extract_table2.py and the five "
            "data files listed under output_sha256 in SOURCE.json (see data/README.md, "
            "'Source and provenance')."
        )
    source = json.loads(source_file.read_text())
    expected = dict(source["output_sha256"])
    expected["extract_table2.py"] = source["extraction_script_sha256"]
    for fname, digest in sorted(expected.items()):
        path = package_dir / fname
        if not path.exists():
            raise RawDataUnavailable(f"{path} is missing from the arXiv package.")
        if sha256_of(path) != digest:
            raise ValueError(f"{path} does not match the SHA-256 recorded in SOURCE.json.")
    return source


def read_arxiv_table2(path: Path = ARXIV_DIR / ARXIV_TABLE) -> pd.DataFrame:
    """Read the arXiv-extracted Table 2 JSON into the same frame as :func:`read_table2`.

    ``null`` values become NaN (never zero). The given ``note_codes`` must
    agree with :func:`parse_note_codes` applied to ``note_text``; any
    disagreement or non-numeric value is reported in ``parse_issues``.
    """
    rows = json.loads(Path(path).read_text())["rows"]
    records = []
    for row in rows:
        missing = [k for k in (*ARXIV_FIELDS, "source_row", "note_codes") if k not in row]
        if missing:
            raise ValueError(f"arXiv row {row.get('source_row')} lacks fields {missing}")
        rec: dict = {"source_row": int(row["source_row"])}
        issues = []
        for field, label in ARXIV_FIELDS.items():
            value = row[field]
            if label in NUMERIC_LABELS:
                if value is None:
                    value = math.nan
                elif isinstance(value, bool) or not isinstance(value, (int, float)):
                    issues.append(f"{label}={value!r} not numeric")
                    value = math.nan
                else:
                    value = float(value)
            else:
                value = str(value).strip()
            rec[label] = value
        try:
            if tuple(row["note_codes"]) != parse_note_codes(rec["Note"]):
                issues.append(f"note_codes {row['note_codes']} disagree with note text {rec['Note']!r}")
        except ValueError:
            pass  # unparsable note text is reported by select_sample
        rec["parse_issues"] = "; ".join(issues)
        records.append(rec)
    return pd.DataFrame.from_records(records)


# Reasons used by select_sample -> reasons used by the independent arXiv check.
_INDEPENDENT_REASON = {
    "not_rv_baseline": ("not_baseline_rv",),
    "missing_radius": ("observed_radius_outside_inclusive_1_to_4",),
    "radius_outside_1_4": ("observed_radius_outside_inclusive_1_to_4",),
    "upper_limit_only": ("upper_limit_only_notes_",),
    "missing_mass": ("missing_measurement_or_uncertainty",),
    "invalid_mass_uncertainty": ("missing_measurement_or_uncertainty", "nonpositive_uncertainty"),
    "invalid_radius_uncertainty": ("missing_measurement_or_uncertainty", "nonpositive_uncertainty"),
}


def compare_with_independent_checks(sample: pd.DataFrame, audit: pd.DataFrame, package_dir: Path = ARXIV_DIR) -> list[str]:
    """Compare a selection with the arXiv package's independent outputs.

    Checks, for all rows, name and inclusion per ``source_row`` and that our
    first exclusion reason is among the independent reasons; for selected
    rows, exact equality of name, order and m/r values and errors; and the
    headline counts. Returns a list of discrepancies (empty when all agree).
    """
    package_dir = Path(package_dir)
    ind_sample = json.loads((package_dir / "independent_selected_sample.json").read_text())
    ind_audit = {r["source_row"]: r for r in json.loads((package_dir / "independent_selection_audit.json").read_text())}
    counts = json.loads((package_dir / "independent_count_check.json").read_text())
    problems = []

    if set(audit["source_row"]) != set(ind_audit):
        problems.append("audit rows differ from the independent audit")
    for rec in audit.to_dict("records"):
        ind = ind_audit.get(rec["source_row"])
        if ind is None:
            continue
        if rec["name"] != ind["name"]:
            problems.append(f"row {rec['source_row']}: name {rec['name']!r} vs {ind['name']!r}")
        if (rec["status"] == "included") != ind["included"]:
            problems.append(f"row {rec['source_row']} {rec['name']}: status {rec['status']} vs included={ind['included']}")
        if rec["status"] != "included":
            key = rec["reason"].split(" ")[0]
            allowed = _INDEPENDENT_REASON.get(key, ())
            if not any(r.startswith(a) for r in ind["exclusion_reasons"] for a in allowed):
                problems.append(f"row {rec['source_row']} {rec['name']}: reason {rec['reason']!r} not in {ind['exclusion_reasons']}")

    ours = sample[["source_row", "name", "m_obs", "m_err", "r_obs", "r_err"]].to_dict("records")
    theirs = [{k: r[k] for k in ("source_row", "name", "m_obs", "m_err", "r_obs", "r_err")} for r in ind_sample]
    if len(ours) != len(theirs):
        problems.append(f"selected {len(ours)} rows vs {len(theirs)} independently")
    for a, b in zip(ours, theirs):
        if a != b:
            problems.append(f"selected row differs: {a} vs {b}")

    codes = audit["note_codes"].map(lambda s: {int(c) for c in str(s).split(";") if c})
    baseline = codes.map(lambda c: BASELINE_NOTE in c)
    in_range = baseline & audit["r_obs"].between(RADIUS_MIN, RADIUS_MAX)
    ours_counts = {
        "source_table_rows": len(audit),
        "baseline_rv_rows": int(baseline.sum()),
        "baseline_and_inclusive_radius_range": int(in_range.sum()),
        "upper_limit_rows_in_that_range": int((in_range & codes.map(lambda c: bool(c & set(UPPER_LIMIT_NOTES)))).sum()),
        "selected_rows": len(sample),
    }
    for k, v in ours_counts.items():
        if counts.get(k) != v:
            problems.append(f"count {k}: {v} vs independent {counts.get(k)}")
    neg = sorted(sample.loc[sample["m_obs"] < 0, "name"])
    if neg != sorted(r["name"] for r in counts["negative_mass_rows"]):
        problems.append(f"negative-mass planets {neg} vs {counts['negative_mass_rows']}")
    return problems


def read_refs(path: Path) -> dict[str, str]:
    """Map reference codes in refs.dat to their text.

    Provisional: the refs.dat layout has not been checked against the ReadMe
    yet, so each line is read as "<code> <text>" (first whitespace-separated
    token is the code). Continuation lines without a code are appended.
    """
    refs: dict[str, str] = {}
    last = None
    for line in Path(path).read_text(errors="replace").splitlines():
        if not line.strip():
            continue
        if line[:1].isspace() and last is not None:
            refs[last] += " " + line.strip()
            continue
        code, _, rest = line.strip().partition(" ")
        refs[code] = rest.strip()
        last = code
    return refs


# --------------------------------------------------------------------------
# Selection
# --------------------------------------------------------------------------


def _finite(x: float) -> bool:
    return x is not None and not (isinstance(x, float) and math.isnan(x)) and math.isfinite(x)


def select_sample(
    table: pd.DataFrame,
    refs: Mapping[str, str] | None = None,
    upper_limit_policy: Mapping[int, str] | None = None,
) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Apply the proposal's selection to a parsed table2.

    Criteria, checked in this order (the audit reports the first that fails):

    1. fields parse cleanly (else ``unresolved``)
    2. note 0 present: RV baseline sample
    3. finite observed radius with RADIUS_MIN <= Robs <= RADIUS_MAX (inclusive)
    4. no upper-limit note (4/5/6) unless its policy is ``"keep"``;
       ``"exclude"`` -> excluded, ``"unresolved"`` -> unresolved. The original
       values stay in the audit, flagged by ``mass_upper_bound_note``.
    5. finite observed mass (any sign, zero included)
    6. finite, strictly positive e_Mobs and e_Robs
    7. planet name unique among rows passing 1-6 (else all copies unresolved)

    Returns ``(sample, audit)``. ``audit`` has one row per table row with
    ``status`` in {"included", "excluded", "unresolved"} and a ``reason``.
    ``sample`` holds the included rows in catalogue order with
    :data:`SAMPLE_COLUMNS`.
    """
    refs = refs or {}
    policy = dict(UPPER_LIMIT_POLICY if upper_limit_policy is None else upper_limit_policy)
    rows = []
    for rec in table.to_dict("records"):
        status, reason = "included", ""
        codes: tuple[int, ...] = ()
        try:
            codes = parse_note_codes(rec["Note"])
        except ValueError as exc:
            status, reason = "unresolved", f"note_parse_error: {exc}"
        if status == "included" and rec.get("parse_issues"):
            status, reason = "unresolved", f"field_parse_error: {rec['parse_issues']}"
        if status == "included" and BASELINE_NOTE not in codes:
            status, reason = "excluded", "not_rv_baseline"
        if status == "included" and not _finite(rec["Robs"]):
            status, reason = "excluded", "missing_radius"
        if status == "included" and not (RADIUS_MIN <= rec["Robs"] <= RADIUS_MAX):
            status, reason = "excluded", "radius_outside_1_4"
        if status == "included":
            for code in UPPER_LIMIT_NOTES:
                if code in codes:
                    action = policy.get(code, "unresolved")
                    if action == "exclude":
                        status, reason = "excluded", f"upper_limit_only (note {code}: {UPPER_LIMIT_NOTE_MEANING[code]})"
                    elif action != "keep":
                        status, reason = "unresolved", f"upper_limit_note_unverified (note {code})"
                    if status != "included":
                        break
        if status == "included" and not _finite(rec["Mobs"]):
            status, reason = "excluded", "missing_mass"
        if status == "included" and not (_finite(rec["e_Mobs"]) and rec["e_Mobs"] > 0):
            status, reason = "excluded", "invalid_mass_uncertainty"
        if status == "included" and not (_finite(rec["e_Robs"]) and rec["e_Robs"] > 0):
            status, reason = "excluded", "invalid_radius_uncertainty"
        rows.append(
            {
                "source_row": rec["source_row"],
                "name": rec["Name"],
                "status": status,
                "reason": reason,
                "m_obs": rec["Mobs"],
                "m_err": rec["e_Mobs"],
                "r_obs": rec["Robs"],
                "r_err": rec["e_Robs"],
                "period": rec["Period"],
                "note_raw": rec["Note"],
                "note_codes": ";".join(str(c) for c in codes),
                # True: row flagged by notes 4-6 (upper-limit information); e_Mobs is not a 1-sigma error
                "mass_upper_bound_note": any(c in UPPER_LIMIT_NOTES for c in codes),
                "ref_1": rec["1Ref"],
                "ref_mr": rec["MRRef"],
            }
        )
    audit = pd.DataFrame(rows).sort_values("source_row", kind="stable").reset_index(drop=True)

    inc = audit["status"] == "included"
    dup = inc & audit["name"].where(inc).duplicated(keep=False)
    audit.loc[dup, ["status", "reason"]] = ["unresolved", "duplicate_name"]

    sample = audit[audit["status"] == "included"].copy()
    sample["ref_1_text"] = sample["ref_1"].map(lambda c: refs.get(c, ""))
    sample["ref_mr_text"] = sample["ref_mr"].map(lambda c: refs.get(c, ""))
    sample = sample[list(SAMPLE_COLUMNS)].reset_index(drop=True)
    return sample, audit


# --------------------------------------------------------------------------
# Validation and loading
# --------------------------------------------------------------------------


def validate_sample(sample: pd.DataFrame, upper_limit_policy: Mapping[int, str] | None = None) -> None:
    """Raise ``ValueError`` if any row violates the documented selection rules."""
    policy = UPPER_LIMIT_POLICY if upper_limit_policy is None else upper_limit_policy
    problems = []
    missing = [c for c in SAMPLE_COLUMNS if c not in sample.columns]
    if missing:
        raise ValueError(f"sample is missing columns: {missing}")
    num = sample[["m_obs", "m_err", "r_obs", "r_err"]].astype(float)
    if not np.isfinite(num.to_numpy()).all():
        problems.append("non-finite measurement or uncertainty")
    if not ((num["m_err"] > 0) & (num["r_err"] > 0)).all():
        problems.append("non-positive measurement uncertainty")
    if not num["r_obs"].between(RADIUS_MIN, RADIUS_MAX).all():
        problems.append(f"radius outside [{RADIUS_MIN}, {RADIUS_MAX}]")
    if sample["name"].duplicated().any():
        problems.append("duplicate planet names")
    if sample["source_row"].duplicated().any():
        problems.append("duplicate source rows")
    if not sample["source_row"].is_monotonic_increasing:
        problems.append("rows not in catalogue order")
    for codes in sample["note_codes"].fillna("").astype(str):
        parsed = {int(c) for c in codes.split(";") if c}
        if BASELINE_NOTE not in parsed:
            problems.append(f"row without baseline note 0 (codes {codes!r})")
        bad = [c for c in UPPER_LIMIT_NOTES if c in parsed and policy.get(c) != "keep"]
        if bad:
            problems.append(f"row with upper-limit note(s) {bad} included")
    if problems:
        raise ValueError("sample validation failed: " + "; ".join(sorted(set(problems))))


def load_sample(path: Path = SAMPLE_PATH, validate: bool = True) -> pd.DataFrame:
    """Load the modelling-ready planet sample.

    Columns (see :data:`SAMPLE_COLUMNS`): ``m_obs``/``m_err`` in Earth masses
    and ``r_obs``/``r_err`` in Earth radii, linear scale, uncertainties as
    reported 1-sigma values. ``m_obs`` can be zero or negative; these are
    genuine noisy estimates and must not be dropped or log-transformed.

    With ``validate=True`` the table is checked with :func:`validate_sample`.
    A warning is issued if the neighbouring selection audit lists unresolved
    rows, meaning the sample is still provisional.
    """
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(
            f"{path} not found. Generate it from the repository root with:\n"
            "  python scripts/01_prepare_observational_data.py"
        )
    text_cols = ("name", "note_raw", "note_codes", "ref_1", "ref_mr", "ref_1_text", "ref_mr_text")
    df = pd.read_csv(path, dtype={c: str for c in text_cols}, keep_default_na=False, na_values=[""])
    for c in ("note_raw", "note_codes", "ref_1", "ref_mr", "ref_1_text", "ref_mr_text"):
        df[c] = df[c].fillna("").astype(str)
    if validate:
        validate_sample(df)
    audit_path = path.with_name(AUDIT_PATH.name)
    if audit_path.exists():
        n_unres = int((pd.read_csv(audit_path)["status"] == "unresolved").sum())
        if n_unres:
            warnings.warn(
                f"{n_unres} catalogue row(s) are unresolved (see {audit_path.name}); "
                "the sample is provisional.",
                stacklevel=2,
            )
    return df


def summarise(sample: pd.DataFrame, audit: pd.DataFrame) -> dict:
    """Counts and ranges describing a selection, for the summary report."""
    reasons = audit.loc[audit["status"] != "included"].groupby(["status", "reason"]).size()
    baseline = audit["note_codes"].map(lambda s: str(BASELINE_NOTE) in str(s).split(";"))
    on_edge = audit["r_obs"].isin([RADIUS_MIN, RADIUS_MAX])
    return {
        "n_catalogue_rows": int(len(audit)),
        "n_rv_baseline": int(baseline.sum()),
        "n_baseline_in_radius_range": int((baseline & audit["r_obs"].between(RADIUS_MIN, RADIUS_MAX)).sum()),
        "radius_boundary_rows": audit.loc[on_edge, ["source_row", "name", "r_obs", "status", "reason"]].fillna("").to_dict("records"),
        "n_selected": int(len(sample)),
        "n_unresolved": int((audit["status"] == "unresolved").sum()),
        "n_negative_mass": int((sample["m_obs"] < 0).sum()),
        "n_zero_mass": int((sample["m_obs"] == 0).sum()),
        "n_radius_on_boundary": int(sample["r_obs"].isin([RADIUS_MIN, RADIUS_MAX]).sum()),
        "m_obs_range": (float(sample["m_obs"].min()), float(sample["m_obs"].max())) if len(sample) else None,
        "m_err_range": (float(sample["m_err"].min()), float(sample["m_err"].max())) if len(sample) else None,
        "r_obs_range": (float(sample["r_obs"].min()), float(sample["r_obs"].max())) if len(sample) else None,
        "r_err_range": (float(sample["r_err"].min()), float(sample["r_err"].max())) if len(sample) else None,
        "m_err_median": float(sample["m_err"].median()) if len(sample) else None,
        "r_err_median": float(sample["r_err"].median()) if len(sample) else None,
        "negative_mass_rows": sample.loc[sample["m_obs"] < 0, ["source_row", "name", "m_obs", "m_err", "r_obs", "r_err"]].to_dict("records"),
        "non_included_by_reason": {f"{s}: {r}": int(n) for (s, r), n in reasons.items()},
    }
