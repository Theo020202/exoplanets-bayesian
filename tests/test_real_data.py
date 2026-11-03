"""Checks on the REAL observations (arXiv v2 Table 2 package in data/raw/).

Skipped when the package is absent. These protect the prepared sample against
regressions; the artificial selection-rule tests are in test_data.py.
"""

import pytest

from exoplanets_bayesian import data

pytestmark = pytest.mark.skipif(not (data.ARXIV_DIR / "SOURCE.json").exists(), reason="arXiv package not in data/raw/")


@pytest.fixture(scope="module")
def selection():
    data.verify_arxiv_package()
    return data.select_sample(data.read_arxiv_table2())


def test_real_selection_matches_independent_checks(selection):
    sample, audit = selection
    assert data.compare_with_independent_checks(sample, audit) == []
    data.validate_sample(sample)
    assert len(audit) == 90 and (audit["status"] != "unresolved").all()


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


def test_processed_csv_matches_fresh_selection(selection):
    if not data.SAMPLE_PATH.exists():
        pytest.skip("processed sample not generated yet")
    sample, _ = selection
    loaded = data.load_sample()
    assert loaded[["source_row", "name", "m_obs", "m_err", "r_obs", "r_err"]].equals(
        sample[["source_row", "name", "m_obs", "m_err", "r_obs", "r_err"]].reset_index(drop=True))
