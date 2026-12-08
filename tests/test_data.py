"""Selection-behaviour tests on ARTIFICIAL fixtures (see conftest.py)."""

import hashlib
import json
import subprocess
import sys
from pathlib import Path

import pandas as pd
import pytest
from conftest import FAKE_ROWS, fake_line

from exoplanets_bayesian import data

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "01_prepare_observational_data.py"
EXPECTED = {row[0]: row[6] for row in FAKE_ROWS}


@pytest.mark.parametrize(
    "note, codes",
    [("0", (0,)), ("0,4", (0, 4)), ("0 5", (0, 5)), ("0;6", (0, 6)), ("04", (0, 4)), ("", ()), ("  ", ())],
)
def test_parse_note_codes(note, codes):
    assert data.parse_note_codes(note) == codes


def test_parse_note_codes_rejects_garbage():
    with pytest.raises(ValueError):
        data.parse_note_codes("0x")


def test_compound_note_with_four_is_not_read_as_plain_baseline():
    # "0,4" must yield the separate code 4, not just a string starting with 0.
    assert 4 in data.parse_note_codes("0,4")


def test_read_table2_uses_documented_columns(fake_raw_dir):
    t = data.read_table2(fake_raw_dir / "table2.dat")
    assert len(t) == len(FAKE_ROWS)
    first = t.iloc[0]
    assert (first["Name"], first["Mobs"], first["e_Mobs"], first["Robs"], first["e_Robs"]) == ("FAKE-001", 5.0, 1.0, 2.0, 0.1)
    assert first["1Ref"] == "r1" and first["MRRef"] == "r2" and first["Note"] == "0"
    assert t["source_row"].tolist() == list(range(1, len(FAKE_ROWS) + 1))


def test_selection_outcomes(fake_raw_dir):
    t = data.read_table2(fake_raw_dir / "table2.dat")
    sample, audit = data.select_sample(t, data.read_refs(fake_raw_dir / "refs.dat"))
    assert dict(zip(audit["name"], audit["status"])) == EXPECTED
    assert len(audit) == len(t)  # every row audited
    data.validate_sample(sample)
    assert sample["ref_1_text"].eq("FAKE reference one").all()


# ARTIFICIAL refs.dat in the CDS style: right-aligned numeric codes (1-9 carry
# leading blanks) and continuation lines indented to the text column. The real
# refs.dat has not been available (see data/README.md).
FAKE_CDS_REFS = """\
  1 FAKE Author A. 2010, ApJ, 1, 1
  9 FAKE Author B. 2011, ApJ, 2, 2,
    continued over a second line
    and a third
 23 FAKE Author C. 2012, AJ, 3, 3
 37 FAKE Author D. 2013, MNRAS, 4, 4
    2013 continuation starting with digits
100 FAKE Author E. 2014, A&A, 5, 5
"""


def test_read_refs_leading_whitespace_codes_and_continuations(tmp_path):
    p = tmp_path / "refs.dat"
    p.write_text(FAKE_CDS_REFS)
    refs = data.read_refs(p)
    assert list(refs) == ["1", "9", "23", "37", "100"]
    assert refs["1"] == "FAKE Author A. 2010, ApJ, 1, 1"
    assert refs["9"] == "FAKE Author B. 2011, ApJ, 2, 2, continued over a second line and a third"
    assert refs["37"] == "FAKE Author D. 2013, MNRAS, 4, 4 2013 continuation starting with digits"
    assert refs["100"] == "FAKE Author E. 2014, A&A, 5, 5"


def test_read_refs_unindented_layout_unchanged(fake_raw_dir):
    assert data.read_refs(fake_raw_dir / "refs.dat") == {"r1": "FAKE reference one", "r2": "FAKE reference two"}


def test_multiple_reference_codes_resolved_in_order(tmp_path):
    p = tmp_path / "refs.dat"
    p.write_text(FAKE_CDS_REFS)
    refs = data.read_refs(p)
    assert data.resolve_refs("37,23", refs) == f"{refs['37']}; {refs['23']}"
    assert data.resolve_refs("23,37", refs) == f"{refs['23']}; {refs['37']}"
    assert data.resolve_refs("1", refs) == refs["1"]
    assert data.resolve_refs("", refs) == "" and data.resolve_refs("999", refs) == ""

    lines = [fake_line("FAKE-M1", "5.00", "1.00", "2.00", "0.10", "0", ref1="9", mrref="37,23")]
    (tmp_path / "table2.dat").write_text("\n".join(lines) + "\n")
    sample, _ = data.select_sample(data.read_table2(tmp_path / "table2.dat"), refs)
    row = sample.iloc[0]
    assert (row["ref_1"], row["ref_mr"]) == ("9", "37,23")  # original codes kept
    assert row["ref_1_text"] == refs["9"]
    assert row["ref_mr_text"] == f"{refs['37']}; {refs['23']}"


def test_negative_and_zero_masses_retained_unchanged(fake_raw_dir):
    sample, _ = data.select_sample(data.read_table2(fake_raw_dir / "table2.dat"))
    m = dict(zip(sample["name"], sample["m_obs"]))
    assert m["FAKE-002"] == -1.2 and m["FAKE-003"] == 0.0
    assert dict(zip(sample["name"], sample["m_err"]))["FAKE-002"] == 2.5


def test_upper_limit_notes_excluded_with_original_values_kept(fake_raw_dir):
    sample, audit = data.select_sample(data.read_table2(fake_raw_dir / "table2.dat"))
    ul = {"FAKE-009": 4, "FAKE-010": 5, "FAKE-015": 6}
    assert not sample["name"].isin(list(ul)).any()
    a = audit.set_index("name")
    for name, code in ul.items():
        assert a.loc[name, "status"] == "excluded"
        assert a.loc[name, "reason"].startswith(f"upper_limit_only (note {code}:")
        assert a.loc[name, "mass_upper_bound_note"]
    # bounds are preserved as printed, not converted into 1-sigma errors
    assert (a.loc["FAKE-009", "m_obs"], a.loc["FAKE-009", "m_err"]) == (7.0, 12.0)
    assert (a.loc["FAKE-015", "m_obs"], a.loc["FAKE-015", "m_err"]) == (-0.5, 9.0)
    assert not a.loc["FAKE-001", "mass_upper_bound_note"]


def test_upper_limit_policy_unresolved_override(fake_raw_dir):
    t = data.read_table2(fake_raw_dir / "table2.dat")
    _, audit = data.select_sample(t, upper_limit_policy={4: "unresolved", 5: "exclude", 6: "exclude"})
    row = audit.set_index("name").loc["FAKE-009"]
    assert (row["status"], row["reason"]) == ("unresolved", "upper_limit_note_unverified (note 4)")


def test_plot_places_points_at_measured_coordinates(fake_raw_dir):
    import matplotlib

    matplotlib.use("Agg")
    from exoplanets_bayesian.plotting import plot_mass_radius

    sample, _ = data.select_sample(data.read_table2(fake_raw_dir / "table2.dat"))
    ax = plot_mass_radius(sample)
    plotted = set()
    for container in ax.containers:
        line = container.lines[0]
        plotted |= set(zip(line.get_xdata(), line.get_ydata()))
    assert plotted == set(zip(sample["r_obs"], sample["m_obs"]))
    assert (3.0, 0.0) in plotted and (1.5, -1.2) in plotted  # zero exactly on y=0, negative unshifted
    assert ax.get_yscale() == "linear" and ax.get_xscale() == "linear"


def test_duplicate_names_flagged_unresolved(tmp_path):
    p = tmp_path / "table2.dat"
    p.write_text(fake_line("FAKE-D", "1.00", "1.00", "2.00", "0.10", "0") + "\n" + fake_line("FAKE-D", "2.00", "1.00", "2.10", "0.10", "0") + "\n")
    sample, audit = data.select_sample(data.read_table2(p))
    assert sample.empty and (audit["reason"] == "duplicate_name").all()


def test_validate_sample_rejects_violations(fake_raw_dir):
    sample, _ = data.select_sample(data.read_table2(fake_raw_dir / "table2.dat"))
    for col, val in [("m_err", 0.0), ("r_obs", 4.5), ("m_obs", float("nan"))]:
        bad = sample.copy()
        bad.loc[0, col] = val
        with pytest.raises(ValueError):
            data.validate_sample(bad)


def test_readme_layout_check(fake_raw_dir):
    assert data.check_readme_layout(fake_raw_dir / "ReadMe") == []
    shifted = (fake_raw_dir / "ReadMe").read_text().replace("22- 26  F5.2", "21- 26  F6.2")
    (fake_raw_dir / "ReadMe").write_text(shifted)
    assert any("Mobs" in p for p in data.check_readme_layout(fake_raw_dir / "ReadMe"))


def test_missing_raw_files_offline_gives_actionable_error(tmp_path):
    with pytest.raises(data.RawDataUnavailable) as exc:
        data.ensure_raw_files(tmp_path, offline=True)
    msg = str(exc.value)
    assert "table2.dat" in msg and str(tmp_path) in msg and "cdsarc" in msg


def test_manual_files_registered_and_tampering_detected(fake_raw_dir):
    prov = data.ensure_raw_files(fake_raw_dir, offline=True)
    assert prov["table2.dat"]["source_url"].startswith("manually supplied")
    with open(fake_raw_dir / "table2.dat", "a") as f:
        f.write("x\n")
    with pytest.raises(ValueError, match="checksum"):
        data.ensure_raw_files(fake_raw_dir, offline=True)


README_MARKERS = (
    "<!-- BEGIN GENERATED SAMPLE SUMMARY: written by scripts/01_prepare_observational_data.py, do not edit -->",
    "<!-- END GENERATED SAMPLE SUMMARY -->",
)


def _fixture_cmd(raw, out, readme):
    return [sys.executable, str(SCRIPT), "--source", "cds", "--offline", "--raw-dir", str(raw),
            "--processed-dir", str(out / "processed"), "--results-dir", str(out / "results"), "--readme", str(readme)]


def test_script_end_to_end_on_fixtures(fake_raw_dir, tmp_path):
    out = tmp_path / "out"
    readme = tmp_path / "README.md"
    readme.write_text(f"# Intro kept\n\n{README_MARKERS[0]}\nstale text\n{README_MARKERS[1]}\n\nOutro kept\n")
    cmd = _fixture_cmd(fake_raw_dir, out, readme)
    before = {f: (fake_raw_dir / f).read_bytes() for f in data.RAW_FILES}
    subprocess.run(cmd, check=True, capture_output=True)
    first = {p: p.read_bytes() for p in (out / "processed" / "planet_sample.csv", readme)}
    subprocess.run(cmd, check=True, capture_output=True)
    assert {p: p.read_bytes() for p in first} == first  # reproducible; README block not duplicated
    text = readme.read_text()
    assert text.startswith("# Intro kept\n") and text.endswith("\nOutro kept\n") and "stale text" not in text
    assert text.count(README_MARKERS[0]) == 1 and "| **selected** | **5**" in text
    assert before == {f: (fake_raw_dir / f).read_bytes() for f in data.RAW_FILES}  # raw untouched
    produced = sorted(p.relative_to(out).as_posix() for p in out.rglob("*") if p.is_file())
    assert produced == ["processed/planet_sample.csv", "processed/selection_audit.csv", "results/figures/mass_radius_observed.pdf"]
    with pytest.warns(UserWarning, match="provisional"):
        loaded = data.load_sample(out / "processed" / "planet_sample.csv")
    assert loaded["name"].tolist() == [n for n, s in EXPECTED.items() if s == "included"]


def test_script_refuses_readme_without_markers(fake_raw_dir, tmp_path):
    readme = tmp_path / "README.md"
    readme.write_text("# no markers here\n")
    r = subprocess.run(_fixture_cmd(fake_raw_dir, tmp_path / "out", readme), capture_output=True, text=True)
    assert r.returncode == 1 and "marker" in r.stderr
    assert readme.read_text() == "# no markers here\n" and not (tmp_path / "out").exists()


def test_script_without_raw_files_exits_with_message(tmp_path):
    readme = tmp_path / "README.md"
    readme.write_text(f"{README_MARKERS[0]}\n{README_MARKERS[1]}\n")
    r = subprocess.run(_fixture_cmd(tmp_path / "raw", tmp_path / "out", readme), capture_output=True, text=True)
    assert r.returncode == 2
    assert "table2.dat" in r.stderr and "No outputs were written" in r.stderr
    assert not (tmp_path / "out").exists()


# --- arXiv JSON input route (ARTIFICIAL rows) ------------------------------


def _fake_arxiv_json(path, rows):
    path.write_text(json.dumps({"schema_version": 1, "rows": rows}))
    return path


def _fake_arxiv_row(i, name, m, me, r, re_, note, codes):
    return {"source_row": i, "name": name, "period_days": 1.0, "m_obs": m, "m_err": me, "r_obs": r, "r_err": re_,
            "first_reference": "Fake(2000)", "mass_radius_reference": "Fake(2001), Fake(2002)", "note_text": note, "note_codes": codes}


def test_read_arxiv_table2_maps_fields_and_keeps_nulls_as_nan(tmp_path):
    p = _fake_arxiv_json(tmp_path / "t.json", [
        _fake_arxiv_row(1, "FAKE-A", -2.0, 3.0, 2.0, 0.1, "0,1", [0, 1]),
        _fake_arxiv_row(2, "FAKE-B", None, 9.0, 2.0, 0.1, "0,4", [0, 4]),
        _fake_arxiv_row(3, "FAKE-C", 4.0, 1.0, 4.0, 0.2, "", []),
    ])
    t = data.read_arxiv_table2(p)
    assert t.loc[0, "Mobs"] == -2.0 and t.loc[0, "MRRef"] == "Fake(2001), Fake(2002)"
    assert pd.isna(t.loc[1, "Mobs"]) and t.loc[1, "e_Mobs"] == 9.0  # null -> NaN, never 0
    assert (t["parse_issues"] == "").all()
    sample, audit = data.select_sample(t)
    assert sample["name"].tolist() == ["FAKE-A"]
    assert audit.set_index("name").loc["FAKE-B", "reason"].startswith("upper_limit_only (note 4")
    assert audit.set_index("name").loc["FAKE-C", "reason"] == "not_rv_baseline"  # blank note


def test_read_arxiv_table2_flags_inconsistent_note_codes(tmp_path):
    p = _fake_arxiv_json(tmp_path / "t.json", [_fake_arxiv_row(1, "FAKE-X", 1.0, 1.0, 2.0, 0.1, "0,4", [0])])
    sample, audit = data.select_sample(data.read_arxiv_table2(p))
    assert sample.empty and audit.loc[0, "status"] == "unresolved"


def _fake_arxiv_package(pkg, rows, extra_listed=()):
    """A reduced package like the delivered one: SOURCE.json lists the full extraction
    output, but only the table, the TeX excerpt and the script are written."""
    pkg.mkdir()
    _fake_arxiv_json(pkg / data.ARXIV_TABLE, rows)
    (pkg / "table2_original_rows.tex").write_text("FAKE & rows \\\\\n")
    (pkg / "extract_table2.py").write_text("# FAKE extraction script\n")
    omitted = {name: f"FAKE {name}\n" for name in data.ARXIV_OMITTED}
    hashes = {f: data.sha256_of(pkg / f) for f in (data.ARXIV_TABLE, "table2_original_rows.tex")}
    hashes |= {name: hashlib.sha256(text.encode()).hexdigest() for name, text in omitted.items()}
    hashes |= {name: "0" * 64 for name in extra_listed}
    (pkg / "SOURCE.json").write_text(json.dumps({
        "output_sha256": hashes, "extraction_script_sha256": data.sha256_of(pkg / "extract_table2.py")}))
    return omitted


def test_reduced_arxiv_package_verifies_without_omitted_files(tmp_path):
    pkg = tmp_path / "pkg"
    omitted = _fake_arxiv_package(pkg, [_fake_arxiv_row(1, "FAKE-A", 1.0, 1.0, 2.0, 0.1, "0", [0])])
    data.verify_arxiv_package(pkg)  # the three authorized omissions are absent
    for name, text in omitted.items():  # present and unchanged: accepted, but checked
        (pkg / name).write_text(text, newline="\n")
    data.verify_arxiv_package(pkg)
    (pkg / data.ARXIV_OMITTED[0]).write_text("altered\n")
    with pytest.raises(ValueError, match="SHA-256"):
        data.verify_arxiv_package(pkg)


@pytest.mark.parametrize("required", [data.ARXIV_TABLE, "table2_original_rows.tex", "extract_table2.py", "SOURCE.json"])
def test_arxiv_package_rejects_missing_required_file(tmp_path, required):
    pkg = tmp_path / "pkg"
    _fake_arxiv_package(pkg, [])
    (pkg / required).unlink()
    with pytest.raises(data.RawDataUnavailable):
        data.verify_arxiv_package(pkg)


@pytest.mark.parametrize("required", [data.ARXIV_TABLE, "table2_original_rows.tex", "extract_table2.py"])
def test_arxiv_package_rejects_changed_required_file(tmp_path, required):
    pkg = tmp_path / "pkg"
    _fake_arxiv_package(pkg, [])
    with open(pkg / required, "a") as f:
        f.write(" ")
    with pytest.raises(ValueError, match="SHA-256"):
        data.verify_arxiv_package(pkg)


def test_arxiv_package_omissions_are_not_a_general_exemption(tmp_path):
    # Only the three named files may be absent; any other listed file stays required,
    # and SOURCE.json must list the extracted table.
    pkg = tmp_path / "pkg"
    _fake_arxiv_package(pkg, [], extra_listed=("other_output.json",))
    with pytest.raises(data.RawDataUnavailable, match="other_output.json"):
        data.verify_arxiv_package(pkg)
    pkg2 = tmp_path / "pkg2"
    _fake_arxiv_package(pkg2, [])
    src = json.loads((pkg2 / "SOURCE.json").read_text())
    del src["output_sha256"][data.ARXIV_TABLE]
    (pkg2 / "SOURCE.json").write_text(json.dumps(src))
    with pytest.raises(ValueError, match="does not list"):
        data.verify_arxiv_package(pkg2)


@pytest.mark.parametrize("damage", ["not json", "no script hash", "no output hashes", "hash not hex", "hash not string"])
def test_arxiv_package_rejects_malformed_source_record(tmp_path, damage):
    # SOURCE.json has no hash of its own; it is checked for structure, with a clear ValueError.
    pkg = tmp_path / "pkg"
    _fake_arxiv_package(pkg, [])
    src = json.loads((pkg / "SOURCE.json").read_text())
    if damage == "no script hash":
        del src["extraction_script_sha256"]
    elif damage == "no output hashes":
        del src["output_sha256"]
    elif damage == "hash not hex":
        src["output_sha256"][data.ARXIV_TABLE] = "z" * 64
    elif damage == "hash not string":
        src["output_sha256"][data.ARXIV_TABLE] = 12345
    (pkg / "SOURCE.json").write_text("{ broken" if damage == "not json" else json.dumps(src))
    with pytest.raises(ValueError):
        data.verify_arxiv_package(pkg)


def test_script_runs_on_reduced_arxiv_package_without_recreating_omitted_files(tmp_path):
    pkg = tmp_path / "pkg"
    _fake_arxiv_package(pkg, [
        _fake_arxiv_row(1, "FAKE-A", -2.0, 3.0, 2.0, 0.1, "0,1", [0, 1]),
        _fake_arxiv_row(2, "FAKE-B", None, 9.0, 2.0, 0.1, "0,4", [0, 4]),
        _fake_arxiv_row(3, "FAKE-C", 4.0, 1.0, 1.0, 0.2, "0", [0]),
    ])
    before = sorted(p.name for p in pkg.iterdir())
    readme = tmp_path / "README.md"
    readme.write_text(f"{README_MARKERS[0]}\n{README_MARKERS[1]}\n")
    out = tmp_path / "out"
    subprocess.run([sys.executable, str(SCRIPT), "--arxiv-dir", str(pkg), "--processed-dir", str(out / "processed"),
                    "--results-dir", str(out / "results"), "--readme", str(readme)], check=True, capture_output=True)
    assert sorted(p.name for p in pkg.iterdir()) == before  # nothing added to the package
    assert not {p.name for p in tmp_path.rglob("*")} & set(data.ARXIV_OMITTED)
    sample = pd.read_csv(out / "processed" / "planet_sample.csv")
    assert sample["name"].tolist() == ["FAKE-A", "FAKE-C"] and sample["m_obs"].tolist() == [-2.0, 4.0]
    assert "Package checksums verified" in readme.read_text()


def test_plot_title_can_be_omitted_for_slides(fake_raw_dir):
    import matplotlib

    matplotlib.use("Agg")
    from exoplanets_bayesian.plotting import OBS_TITLE, plot_mass_radius

    sample, _ = data.select_sample(data.read_table2(fake_raw_dir / "table2.dat"))
    assert plot_mass_radius(sample).get_title() == OBS_TITLE
    assert plot_mass_radius(sample, title=None).get_title() == ""
