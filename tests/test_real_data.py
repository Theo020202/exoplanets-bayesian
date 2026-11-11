"""Checks on the REAL observations (arXiv v2 Table 2 package in data/raw/).

Skipped when the package is absent. The selection is reconciled with the
unchanged TeX row excerpt (table2_original_rows.tex), parsed here with a few
lines of independent code and the documented rules, so the production parser
and selector are not compared with themselves. The artificial selection-rule
tests are in test_data.py.
"""

import math
import re

import pandas as pd
import pytest

from exoplanets_bayesian import data

pytestmark = pytest.mark.skipif(not (data.ARXIV_DIR / "SOURCE.json").exists(), reason="arXiv package not in data/raw/")


@pytest.fixture(scope="module")
def selection():
    data.verify_arxiv_package()  # works with the three authorized omissions absent
    return data.select_sample(data.read_arxiv_table2())


@pytest.fixture(scope="module")
def tex_rows():
    """Rows of the original TeX excerpt: 9 '&'-separated fields per '\\\\'-terminated row."""
    rows = []
    for chunk in (data.ARXIV_DIR / "table2_original_rows.tex").read_text().split("\\\\"):
        chunk = re.sub(r"\\phantom\{[^}]*\}", "", chunk).strip()  # TeX padding, no digits
        if not chunk:
            continue
        f = [x.strip() for x in chunk.split("&")]
        assert len(f) == 9, chunk
        num = [None if v == "---" else float(v) for v in f[1:6]]  # '---' means not given
        rows.append({"source_row": len(rows) + 1, "name": f[0], "period": num[0], "m_obs": num[1], "m_err": num[2],
                     "r_obs": num[3], "r_err": num[4], "ref_1": f[6], "ref_mr": f[7], "note": f[8],
                     "codes": {int(c) for c in f[8].split(",")} if f[8] else set()})
    return rows


def first_failure(row):
    """The documented rules (data/README.md, 'Selection criteria'), in their documented order."""
    if 0 not in row["codes"]:
        return "not_rv_baseline"
    if row["r_obs"] is None:
        return "missing_radius"
    if not 1.0 <= row["r_obs"] <= 4.0:  # observed radius, both ends inclusive
        return "radius_outside_1_4"
    for code in (4, 5, 6):  # upper-limit information
        if code in row["codes"]:
            return f"upper_limit_only (note {code}"
    if row["m_obs"] is None:
        return "missing_mass"
    if not (row["m_err"] or 0) > 0:
        return "invalid_mass_uncertainty"
    if not (row["r_err"] or 0) > 0:
        return "invalid_radius_uncertainty"
    return None


def _same(a, b):
    return (b is None and (a is None or (isinstance(a, float) and math.isnan(a)))) or a == b


def test_extracted_table_matches_tex_excerpt(tex_rows):
    t = data.read_arxiv_table2()
    assert len(t) == len(tex_rows) == 90 and (t["parse_issues"] == "").all()
    for rec, row in zip(t.to_dict("records"), tex_rows):
        assert (rec["source_row"], rec["Name"], rec["Note"], rec["1Ref"], rec["MRRef"]) == (
            row["source_row"], row["name"], row["note"], row["ref_1"], row["ref_mr"])
        for label, key in (("Period", "period"), ("Mobs", "m_obs"), ("e_Mobs", "m_err"), ("Robs", "r_obs"), ("e_Robs", "r_err")):
            assert _same(rec[label], row[key]), (row["name"], label)


def test_every_row_decision_reconciles_with_tex_and_rules(selection, tex_rows):
    sample, audit = selection
    assert audit["name"].tolist() == [r["name"] for r in tex_rows]  # one audit row per source row, in order
    for rec, row in zip(audit.to_dict("records"), tex_rows):
        reason = first_failure(row)
        assert rec["status"] == ("included" if reason is None else "excluded"), row["name"]
        if reason:
            assert rec["reason"].startswith(reason), (row["name"], rec["reason"], reason)
        assert rec["mass_upper_bound_note"] == bool(row["codes"] & {4, 5, 6})
        assert rec["note_codes"] == ";".join(str(c) for c in sorted(row["codes"]))
    assert len({r["name"] for r in tex_rows}) == len(tex_rows)  # no duplicate identities in the source


def test_selected_rows_carry_source_values_notes_and_references(selection, tex_rows):
    sample, _ = selection
    chosen = [r for r in tex_rows if first_failure(r) is None]
    assert sample["source_row"].tolist() == [r["source_row"] for r in chosen]
    for rec, row in zip(sample.to_dict("records"), chosen):
        for col in ("name", "m_obs", "m_err", "r_obs", "r_err", "ref_1", "ref_mr"):
            assert rec[col] == row[col], (row["name"], col)
        assert rec["note_raw"] == row["note"]


def test_stage_counts_from_tex_match_summary(selection, tex_rows):
    sample, audit = selection
    s = data.summarise(sample, audit)
    baseline = [r for r in tex_rows if 0 in r["codes"]]
    in_range = [r for r in baseline if r["r_obs"] is not None and 1.0 <= r["r_obs"] <= 4.0]
    assert (s["n_catalogue_rows"], s["n_rv_baseline"], s["n_baseline_in_radius_range"], s["n_selected"]) == (
        len(tex_rows), len(baseline), len(in_range), len([r for r in tex_rows if first_failure(r) is None]))
    assert s["n_unresolved"] == 0


def test_upper_limit_rows_have_bounds_only(selection, tex_rows):
    # Notes 4-6: the paper prints '---' for the mass and the bound in the sigma column;
    # the audit keeps the bound as printed and never fills in a mass.
    _, audit = selection
    a = audit.set_index("name")
    flagged = [r for r in tex_rows if r["codes"] & {4, 5, 6}]
    assert flagged and all(r["m_obs"] is None for r in flagged)
    for r in flagged:
        assert pd.isna(a.loc[r["name"], "m_obs"]) and a.loc[r["name"], "m_err"] == r["m_err"]
        assert a.loc[r["name"], "status"] == "excluded"


def test_real_negative_masses_and_boundaries(selection):
    sample, audit = selection
    neg = sample.loc[sample["m_obs"] < 0].set_index("name")
    assert neg[["m_obs", "m_err"]].to_dict("index") == {
        "Kepler-100 d": {"m_obs": -4.36, "m_err": 4.1},
        "Kepler-113 c": {"m_obs": -4.6, "m_err": 6.2},
    }
    a = audit.set_index("name")
    assert a.loc["Kepler-68 c", "status"] == "included" and a.loc["Kepler-68 c", "r_obs"] == 1.0
    assert (a.loc["Kepler-4 b", "status"], a.loc["Kepler-4 b", "reason"]) == ("excluded", "not_rv_baseline")
    # outside the range on r_obs although within 1 sigma of it: the cut uses r_obs only
    assert (a.loc["Kepler-106 d", "r_obs"], a.loc["Kepler-106 d", "reason"]) == (0.95, "radius_outside_1_4")


def test_processed_files_match_fresh_selection(selection, tmp_path):
    if not (data.SAMPLE_PATH.exists() and data.AUDIT_PATH.exists()):
        pytest.skip("processed sample not generated yet")
    sample, audit = selection
    sample.to_csv(tmp_path / "s.csv", index=False, lineterminator="\n")
    audit.to_csv(tmp_path / "a.csv", index=False, lineterminator="\n")
    assert (tmp_path / "s.csv").read_bytes() == data.SAMPLE_PATH.read_bytes()
    assert (tmp_path / "a.csv").read_bytes() == data.AUDIT_PATH.read_bytes()
    loaded = data.load_sample()
    assert list(loaded.columns) == list(data.SAMPLE_COLUMNS)
    assert loaded[["source_row", "name", "m_obs", "m_err", "r_obs", "r_err"]].equals(
        sample[["source_row", "name", "m_obs", "m_err", "r_obs", "r_err"]].reset_index(drop=True))
