"""Tests for cross-validation folds and predictive metrics."""

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

from exoplanets_bayesian import validation


def sample_frame(n=12):
    return pd.DataFrame(
        {
            "name": [f"P-{i}" for i in range(n)],
            "m_obs": np.linspace(1.0, 3.0, n),
            "m_err": np.full(n, 0.2),
        }
    )


def test_folds_are_reproducible_and_cover_each_row_once():
    sample = sample_frame(42)
    first = validation.make_folds(sample, n_folds=10, seed=2026)
    second = validation.make_folds(sample, n_folds=10, seed=2026)

    assert [fold.tolist() for fold in first] == [fold.tolist() for fold in second]
    positions = np.concatenate(first)
    assert sorted(positions.tolist()) == list(range(len(sample)))


def test_saved_folds_round_trip(tmp_path):
    sample = sample_frame()
    folds = validation.make_folds(sample, n_folds=3, seed=1)
    path = tmp_path / "folds.csv"
    validation.save_folds(sample, folds, path)
    loaded = validation.load_folds(sample, path)

    assert [fold.tolist() for fold in loaded] == [fold.tolist() for fold in folds]


def test_load_folds_rejects_mismatched_sample(tmp_path):
    sample = sample_frame()
    folds = validation.make_folds(sample, n_folds=3, seed=1)
    path = tmp_path / "folds.csv"
    validation.save_folds(sample, folds, path)
    changed = sample.copy()
    changed.loc[0, "name"] = "different"

    with pytest.raises(ValueError, match="does not match"):
        validation.load_folds(changed, path)


def test_pointwise_lpd_matches_manual_log_mean_density():
    sample = sample_frame(2)
    test_idx = np.array([0, 1])
    true_mass_draws = np.array([[1.0, 2.0], [1.2, 2.2]])
    actual = validation.heldout_log_predictive_density(
        sample,
        test_idx,
        true_mass_draws,
    )
    expected = np.log(
        np.mean(
            norm.pdf(
                sample["m_obs"].to_numpy()[None, :],
                loc=true_mass_draws,
                scale=sample["m_err"].to_numpy()[None, :],
            ),
            axis=0,
        )
    )

    assert np.allclose(actual, expected)


def test_predictive_interval_metrics():
    sample = sample_frame(2)
    predictions = np.array(
        [
            [0.0, 1.0],
            [1.0, 2.0],
            [2.0, 3.0],
            [3.0, 4.0],
        ]
    )
    metrics = validation.predictive_interval_metrics(
        sample,
        np.array([0, 1]),
        predictions,
        interval=0.5,
    )

    assert metrics["lower"].shape == (2,)
    assert metrics["upper"].shape == (2,)
    assert 0.0 <= metrics["coverage"] <= 1.0
    assert np.all(metrics["interval_width"] >= 0)


# ---- parameter recovery (artificial posterior draws, no sampling)

def fake_idata(seed=0, chains=4, draws=500):
    import arviz as az

    rng = np.random.default_rng(seed)
    centres = {"alpha": 1.0, "gamma": 1.3, "sigma": 0.25}
    return az.from_dict(posterior={k: c + 0.1 * rng.standard_normal((chains, draws)) for k, c in centres.items()})


def test_model_input_keeps_only_measurements():
    obs = pd.DataFrame({"sim_id": [1, 2], "name": ["SIM-001", "SIM-002"], "m_obs": [1.0, -0.5],
                        "m_err": [0.3, 0.4], "r_obs": [1.5, 2.0], "r_err": [0.05, 0.06]})
    sample = validation.model_input(obs)
    assert list(sample.columns) == ["m_obs", "m_err", "r_obs", "r_err"]
    assert sample["m_obs"].tolist() == [1.0, -0.5]  # negative mass passed on unchanged
    with pytest.raises(ValueError, match="truth"):
        validation.model_input(obs.assign(m_true=[1.0, 1.0]))


def test_recovery_summary_matches_pooled_quantiles():
    idata = fake_idata()
    truth = {"alpha": 1.0, "gamma": 2.0, "sigma": 0.25}
    table = validation.recovery_summary(idata, truth).set_index("parameter")
    assert list(table.index) == ["alpha", "gamma", "sigma"]
    for name in table.index:
        draws = idata.posterior[name].values.ravel()
        lo, hi = np.quantile(draws, [0.05, 0.95])
        row = table.loc[name]
        assert (row["q05"], row["q95"]) == pytest.approx((lo, hi), rel=1e-12)
        assert row["width"] == pytest.approx(hi - lo)
        assert row["median"] == pytest.approx(np.median(draws), rel=1e-12) and row["true"] == truth[name]
        assert row["contains_true"] == (lo <= truth[name] <= hi)
    assert table.loc["alpha", "contains_true"] and not table.loc["gamma", "contains_true"]
    assert (table["r_hat"] < 1.01).all() and (table["ess_bulk"] > 400).all()


def test_recovery_figure_marks_true_values():
    import matplotlib

    matplotlib.use("Agg")
    from exoplanets_bayesian.plotting import plot_recovery_posteriors

    idata = fake_idata()
    truth = {"alpha": 1.1, "gamma": 1.3, "sigma": 0.3}
    fig = plot_recovery_posteriors(idata, validation.recovery_summary(idata, truth))
    assert len(fig.axes) == 3
    for ax, name in zip(fig.axes, ["alpha", "gamma", "sigma"]):
        dashed = [line for line in ax.get_lines() if line.get_linestyle() == "--"]
        assert len(dashed) == 1 and dashed[0].get_xdata()[0] == truth[name]


# ---- repeated recovery campaign (no sampling: artificial posteriors and fake fit functions)

def fake_campaign_idata(seed=0, chains=4, draws=1000, n=5):
    import arviz as az

    rng = np.random.default_rng(seed)
    post = {k: c + 0.05 * rng.standard_normal((chains, draws)) for k, c in {"alpha": 1.1, "gamma": 1.3, "sigma": 0.3}.items()}
    for name in ("ln_radius_latent", "z", "ln_mass_latent"):
        post[name] = rng.standard_normal((chains, draws, n))
    stats = {"diverging": np.zeros((chains, draws), dtype=bool), "tree_depth": np.full((chains, draws), 4),
             "energy": rng.standard_normal((chains, draws))}
    return az.from_dict(posterior=post, sample_stats=stats)


def test_campaign_plan_seeds_and_ids():
    plan = validation.campaign_plan()
    assert len(plan) == 90 and len({f["fit_id"] for f in plan}) == 90
    for f in plan:
        assert f["data_seed"] == 1000 + f["replicate"] and f["mcmc_seed"] == 2000 + f["replicate"]
    assert {f["error_scale"] for f in plan} == {0.5, 1.0, 2.0}
    assert [f["scenario"] for f in plan[:3]] == ["half", "reference", "double"]  # replicate-major order


def test_campaign_scenarios_are_paired():
    from exoplanets_bayesian.simulation import empirical_error_pairs

    pairs = empirical_error_pairs(pd.DataFrame({"source_row": [1, 2, 3], "m_err": [0.5, 1.0, 3.0], "r_err": [0.02, 0.05, 0.1]}))
    fits = [f for f in validation.campaign_plan() if f["replicate"] == 7]
    results = [validation.campaign_dataset(f, pairs)[0] for f in fits]
    (obs0, truth0) = results[1]
    z0 = (obs0["m_obs"] - truth0["m_true"]) / obs0["m_err"]
    for f, (obs, truth) in zip(fits, results):
        pd.testing.assert_frame_equal(truth, truth0, check_exact=True)
        z = (obs["m_obs"] - truth["m_true"]) / obs["m_err"]
        assert np.allclose(z, z0, rtol=0, atol=1e-12)
        assert np.allclose(obs["m_err"], obs0["m_err"] * f["error_scale"])


def test_fit_record_applies_team_criteria():
    rec = validation.fit_record(fake_campaign_idata(), {"alpha": 1.1, "gamma": 1.3, "sigma": 0.3})
    d = rec["diagnostics"]
    assert d["divergences"] == 0 and d["acceptable"] and d["max_tree_depth"] == 4
    assert set(d["checks"]) == {"no divergences", "all r_hat < 1.01", "all ess_bulk > 400", "all ess_tail > 400"}
    assert [p["parameter"] for p in rec["parameters"]] == ["alpha", "gamma", "sigma"]


def test_run_campaign_resumes_records_failures_and_refuses_other_configs(tmp_path):
    pairs = pd.DataFrame({"source_row": [1, 2], "m_err": [0.5, 1.0], "r_err": [0.02, 0.05]})
    plan = validation.campaign_plan(2)
    truth = {"alpha": 1.1, "gamma": 1.3, "sigma": 0.3}
    calls = []

    def fit_fn(sample, seed):
        calls.append(seed)
        assert list(sample.columns) == ["m_obs", "m_err", "r_obs", "r_err"]  # measurements only
        if seed == 2002:
            raise RuntimeError("boom")
        return fake_campaign_idata(seed)

    recs = validation.run_campaign(plan, tmp_path / "fits", inputs={"x": 1}, fit_fn=fit_fn, error_pairs=pairs,
                                   true_params=truth, trace_dir=tmp_path / "traces", log=lambda *a: None)
    assert [r["status"] for r in recs] == ["completed"] * 3 + ["failed"] * 3
    assert (tmp_path / "traces" / "half_j01.nc").exists() and not (tmp_path / "traces" / "half_j02.nc").exists()
    n_calls = len(calls)
    again = validation.run_campaign(plan, tmp_path / "fits", inputs={"x": 1}, fit_fn=fit_fn, error_pairs=pairs,
                                    true_params=truth, log=lambda *a: None)
    assert len(calls) == n_calls and [r["status"] for r in again] == [r["status"] for r in recs]  # nothing re-run
    with pytest.raises(RuntimeError, match="different configuration"):
        validation.run_campaign(plan, tmp_path / "fits", inputs={"x": 2}, fit_fn=fit_fn, error_pairs=pairs,
                                true_params=truth, log=lambda *a: None)


def test_summarize_campaign_counts_and_formulas():
    rows = []
    errors = [0.1, -0.2, 0.3, 0.0]
    for j, e in enumerate(errors, start=1):
        rows.append({"fit_id": f"reference_j{j:02d}", "scenario": "reference", "replicate": j, "status": "completed",
                     "parameter": "alpha", "true": 1.0, "mean": 1.0 + e, "width": 0.4 + 0.1 * j,
                     "contains_true": j != 3, "acceptable": j != 4})
    rows.append({"fit_id": "reference_j05", "scenario": "reference", "replicate": 5, "status": "failed",
                 "parameter": "alpha", "true": np.nan, "mean": np.nan, "width": np.nan, "contains_true": np.nan,
                 "acceptable": np.nan})
    table = pd.DataFrame(rows)
    s = validation.summarize_campaign(table).iloc[0]
    assert (s["planned"], s["attempted"], s["completed"], s["acceptable"], s["n_used"]) == (30, 5, 4, 3, 4)
    e = np.array(errors)
    assert s["mean_error"] == pytest.approx(e.mean()) and s["rmse"] == pytest.approx(np.sqrt((e**2).mean()))
    assert s["se_mean_error"] == pytest.approx(e.std(ddof=1) / 2)
    assert (s["inside"], s["inclusion"]) == (3, 0.75)  # the failed fit is not a miss
    assert s["wilson_low"] < 0.75 < s["wilson_high"]
    a = validation.summarize_campaign(table, acceptable_only=True).iloc[0]
    assert a["n_used"] == 3 and a["inside"] == 2


def test_paired_differences_use_replicates_completed_in_both():
    rows = []
    for scen, w in (("reference", 0.4), ("double", 0.7)):
        for j in (1, 2, 3):
            status = "failed" if (scen == "double" and j == 3) else "completed"
            rows.append({"fit_id": f"{scen}_j{j}", "scenario": scen, "replicate": j, "status": status, "parameter": "gamma",
                         "true": 1.3, "mean": 1.3 + 0.1 * j, "width": w + 0.01 * j})
    d = validation.paired_differences(pd.DataFrame(rows)).set_index("quantity")
    assert d.loc["width", "n_pairs"] == 2 and d.loc["width", "mean_difference"] == pytest.approx(0.3)


def fake_campaign_summary(shift=0.0):
    rows = []
    for k, scen in enumerate(("half", "reference", "double")):
        for p, true in (("alpha", 1.1), ("gamma", 1.3), ("sigma", 0.3)):
            n = 29 - (k == 0)
            rows.append({"scenario": scen, "parameter": p, "true": true, "n_used": n, "mean_error": 0.01 * (k + 1) + shift,
                         "se_mean_error": 0.02, "mean_width": 0.2 * (k + 1) + shift, "se_mean_width": 0.01,
                         "inside": n - k, "inclusion": (n - k) / n, "wilson_low": 0.7, "wilson_high": 1.0})
    return pd.DataFrame(rows)


# ---- extension of the campaign to 300 replicates (no sampling)

def test_extended_plan_keeps_original_specs_and_seed_mapping():
    original = validation.campaign_plan()
    full = validation.campaign_plan(validation.EXTENDED_REPLICATES)
    new = validation.campaign_plan(validation.EXTENDED_REPLICATES, first=31)
    assert full[:90] == original and full[90:] == new
    assert len(full) == 900 and len({f["fit_id"] for f in full}) == 900 and len(new) == 810
    assert {f["replicate"] for f in new} == set(range(31, 301))
    for f in full:
        assert f["data_seed"] == 1000 + f["replicate"] and f["mcmc_seed"] == 2000 + f["replicate"]
    assert [f["fit_id"] for f in new[:3]] == ["half_j31", "reference_j31", "double_j31"]
    assert new[-1]["fit_id"] == "double_j300"
    with pytest.raises(ValueError):
        validation.campaign_plan(30, first=31)


def _parent_campaign(tmp_path, inputs, fail_seed=None):
    pairs = pd.DataFrame({"source_row": [1, 2], "m_err": [0.5, 1.0], "r_err": [0.02, 0.05]})
    plan = validation.campaign_plan(2)

    def fit_fn(sample, seed):
        if seed == fail_seed:
            raise RuntimeError("boom")
        return fake_campaign_idata(seed)

    validation.run_campaign(plan, tmp_path / "parent", inputs=inputs, fit_fn=fit_fn, error_pairs=pairs,
                            true_params={"alpha": 1.1, "gamma": 1.3, "sigma": 0.3}, log=lambda *a: None)
    return plan, pairs


def test_verify_parent_records_reuses_compatible_fits_only(tmp_path):
    import json

    plan, _ = _parent_campaign(tmp_path, {"x": 1}, fail_seed=2002)
    entries = validation.verify_parent_records(plan, tmp_path / "parent", {"x": 1})
    assert [e["fit_id"] for e in entries] == [f["fit_id"] for f in plan]
    assert [e["status"] for e in entries] == ["completed"] * 3 + ["failed"] * 3  # failures reused as failures
    with pytest.raises(RuntimeError, match="fingerprint differs"):
        validation.verify_parent_records(plan, tmp_path / "parent", {"x": 2})  # other configuration
    with pytest.raises(RuntimeError, match="record missing"):
        validation.verify_parent_records(validation.campaign_plan(3), tmp_path / "parent", {"x": 1})
    path = tmp_path / "parent" / "half_j01.json"
    rec = json.loads(path.read_text())
    path.write_text(json.dumps({**rec, "mcmc_seed": 9999}))
    with pytest.raises(RuntimeError, match="spec differs"):
        validation.verify_parent_records(plan, tmp_path / "parent", {"x": 1})


def test_extension_outputs_are_kept_apart_from_the_parent(tmp_path):
    validation.check_extension_dirs(tmp_path / "recovery_campaign", tmp_path / "recovery_campaign_300")
    for bad in (tmp_path / "recovery_campaign", tmp_path / "recovery_campaign" / "ext", tmp_path):
        with pytest.raises(ValueError, match="separate"):
            validation.check_extension_dirs(tmp_path / "recovery_campaign", bad)


def test_check_records_dir_refuses_foreign_records_and_reports_partial_files(tmp_path):
    new = validation.campaign_plan(33, first=31)
    d = tmp_path / "fits"
    assert validation.check_records_dir(d, new) == {"records_present": 0, "records_missing": 9, "partial_files": []}
    d.mkdir()
    (d / "half_j31.json").write_text("{}")
    (d / "reference_j31.json.part").write_text("{")
    inv = validation.check_records_dir(d, new)
    assert inv["records_present"] == 1 and inv["records_missing"] == 8 and inv["partial_files"] == ["reference_j31.json.part"]
    (d / "half_j01.json").write_text("{}")  # a copy of an original fit does not belong here
    with pytest.raises(RuntimeError, match="outside the plan"):
        validation.check_records_dir(d, new)


def test_resume_after_interruption_redoes_only_unfinished_fits(tmp_path):
    pairs = pd.DataFrame({"source_row": [1, 2], "m_err": [0.5, 1.0], "r_err": [0.02, 0.05]})
    plan = validation.campaign_plan(32, first=31)
    truth = {"alpha": 1.1, "gamma": 1.3, "sigma": 0.3}
    calls = []

    def fit_fn(sample, seed):
        calls.append(seed)
        return fake_campaign_idata(seed)

    validation.run_campaign(plan[:4], tmp_path / "fits", inputs={"x": 1}, fit_fn=fit_fn, error_pairs=pairs,
                            true_params=truth, trace_dir=tmp_path / "tr", log=lambda *a: None)
    (tmp_path / "fits" / "double_j32.json.part").write_text("{")  # interrupted write
    (tmp_path / "tr" / "double_j32.nc").write_text("partial")      # trace without record
    calls.clear()
    recs = validation.run_campaign(plan, tmp_path / "fits", inputs={"x": 1}, fit_fn=fit_fn, error_pairs=pairs,
                                   true_params=truth, trace_dir=tmp_path / "tr", log=lambda *a: None)
    assert calls == [2032, 2032] and [r["fit_id"] for r in recs] == [f["fit_id"] for f in plan]
    assert not (tmp_path / "fits" / "double_j32.json.part").exists()


def test_pairing_check_over_many_replicates():
    pairs = pd.DataFrame({"source_row": [1, 2, 3], "m_err": [0.5, 1.0, 3.0], "r_err": [0.02, 0.05, 0.1]})
    plan = [f for f in validation.campaign_plan(300) if f["replicate"] in (1, 31, 150, 300)]
    res = validation.campaign_pairing_check(plan, pairs)
    assert res["replicates"] == 4 and res["datasets"] == 12 and res["truth_mismatches"] == 0
    assert res["max_z_difference"] < 1e-9 and res["max_scaled_error_difference"] < 1e-12


def test_campaign_counts_and_summary_denominators_with_reuse():
    rows = []
    for j in range(1, 7):
        status = "failed" if j == 5 else "completed"
        rows.append({"fit_id": f"half_j{j:02d}", "scenario": "half", "replicate": j, "status": status,
                     "parameter": "gamma", "true": 1.3 if status == "completed" else np.nan,
                     "mean": 1.3 + 0.01 * j if status == "completed" else np.nan,
                     "width": 0.5 if status == "completed" else np.nan,
                     "contains_true": (j != 2) if status == "completed" else np.nan,
                     "acceptable": (j != 3) if status == "completed" else np.nan})
    table = pd.DataFrame(rows)
    c = validation.campaign_counts(table, planned=300, reused_ids={"half_j01", "half_j02", "half_j03"}).iloc[0]
    assert (c["planned"], c["reused"], c["newly_attempted"], c["completed"], c["failed"], c["acceptable"],
            c["flagged"], c["missing"]) == (300, 3, 3, 5, 1, 4, 1, 294)
    s = validation.summarize_campaign(table, planned=300).iloc[0]
    assert (s["planned"], s["attempted"], s["completed"], s["n_used"], s["inside"]) == (300, 6, 5, 5, 4)
    a = validation.summarize_campaign(table, planned=300, acceptable_only=True).iloc[0]
    assert (a["n_used"], a["inside"]) == (4, 3)  # flagged fit excluded, failed fit never a miss


def test_compare_summaries_is_one_row_per_scenario_and_parameter():
    orig = fake_campaign_summary().assign(rmse=0.1, se_rmse=0.01)
    exp = fake_campaign_summary(shift=0.002).assign(rmse=0.12, se_rmse=0.004)
    cmp = validation.compare_summaries(orig, exp)
    assert len(cmp) == 9
    assert np.allclose(cmp["mean_error_change"], 0.002) and np.allclose(cmp["rmse_change"], 0.02)


def test_talk_figures_plot_the_summary_values_without_notes():
    import matplotlib

    matplotlib.use("Agg")
    from exoplanets_bayesian import plotting

    acc, comp = fake_campaign_summary(), fake_campaign_summary(shift=0.001)
    for name in ("se_mean_width",):
        acc[name] = comp[name] = 0.01
    fig = plotting.plot_campaign300_errors_talk(acc)
    assert fig.get_size_inches() == pytest.approx((5.5, 1.6))
    assert fig._suptitle is None and fig._supxlabel is None  # explanations are on the slide
    for ax, p in zip(fig.axes, ("alpha", "gamma", "sigma")):
        assert np.allclose(ax.containers[0].lines[0].get_ydata(), acc[acc.parameter == p]["mean_error"])
        lo, hi = ax.containers[0].lines[2][0].get_segments()[0][:, 1]
        assert (hi - lo) / 2 == pytest.approx(1.96 * 0.02)
    fig = plotting.plot_campaign300_inclusion_talk(acc, comp)
    ax = fig.axes[1]
    assert np.allclose(ax.containers[0].lines[0].get_ydata(), acc[acc.parameter == "gamma"]["inclusion"])
    assert np.allclose(ax.containers[1].lines[0].get_ydata(), comp[comp.parameter == "gamma"]["inclusion"])
    assert any(line.get_ydata()[0] == 0.9 for line in ax.get_lines() if line.get_linestyle() == "--")
    fig = plotting.plot_campaign300_widths_talk(acc, comp)
    assert np.allclose(fig.axes[0].containers[1].lines[0].get_ydata(), comp[comp.parameter == "alpha"]["mean_width"])


def test_synthetic_panels_share_limits_and_show_every_planet():
    import matplotlib

    matplotlib.use("Agg")
    from exoplanets_bayesian import plotting

    obs = pd.DataFrame({"m_obs": [2.0, -1.0, 9.0], "m_err": [1.0, 2.0, 1.5], "r_obs": [1.1, 2.0, 3.9],
                        "r_err": [0.05, 0.1, 0.1]})
    truth = pd.DataFrame({"m_true": [3.0, 1.5, 10.0], "r_true": [1.0, 2.1, 3.8]})
    params = {"alpha": np.log(3), "gamma": 1.3, "sigma": 0.3}
    t = plotting.plot_synthetic_panel(obs, truth, params, (1.0, 4.0), "truth").axes[0]
    o = plotting.plot_synthetic_panel(obs, truth, params, (1.0, 4.0), "observations").axes[0]
    assert t.get_xlim() == o.get_xlim() and t.get_ylim() == o.get_ylim()
    dots = [line for line in t.get_lines() if line.get_label() == "true planets"][0]
    assert np.allclose(dots.get_xdata(), truth["r_true"]) and np.allclose(dots.get_ydata(), truth["m_true"])
    assert np.allclose(o.containers[0].lines[0].get_ydata(), obs["m_obs"])  # negative mass drawn as is
    assert o.get_ylim()[0] < -1.0 - 2.0 + 1e-9 + 0.5 and t.get_legend() is None
    with pytest.raises(ValueError):
        plotting.plot_synthetic_panel(obs, truth, params, (1.0, 4.0), "other")


# ---- follow-up of initialisation failures (no sampling)

def _records_with_failures(tmp_path, fail_seeds=(2002,), flag_seed=2001):
    pairs = pd.DataFrame({"source_row": [1, 2], "m_err": [0.5, 1.0], "r_err": [0.02, 0.05]})
    plan = validation.campaign_plan(3)
    truth = {"alpha": 1.1, "gamma": 1.3, "sigma": 0.3}

    def fit_fn(sample, seed):
        if seed in fail_seeds:
            raise RuntimeError("Initial evaluation of model at starting point failed!")
        idata = fake_campaign_idata(seed)
        if seed == flag_seed:
            idata.sample_stats["diverging"].values[0, 0] = True  # one divergence: flagged
        return idata

    recs = validation.run_campaign(plan, tmp_path / "fits", inputs={"x": 1}, fit_fn=fit_fn, error_pairs=pairs,
                                   true_params=truth, log=lambda *a: None)
    return recs, pairs, truth, fit_fn


def test_followup_plan_links_each_failure_to_one_new_attempt(tmp_path):
    recs, *_ = _records_with_failures(tmp_path)
    failed = [r for r in recs if r["status"] == "failed"]
    plan = validation.followup_plan(failed)
    assert [f["fit_id"] for f in plan] == [f"{r['fit_id']}_initfix1" for r in failed]
    for f, r in zip(plan, failed):
        assert (f["data_seed"], f["mcmc_seed"], f["error_scale"], f["original_fit_id"], f["attempt"]) == (
            r["data_seed"], r["mcmc_seed"], r["error_scale"], r["fit_id"], 2)
    with pytest.raises(ValueError, match="not a failed record"):
        validation.followup_plan([r for r in recs if r["status"] == "completed"][:1])


def test_followup_view_replaces_only_failures_and_keeps_history(tmp_path):
    recs, pairs, truth, fit_fn = _records_with_failures(tmp_path)
    failed = [r for r in recs if r["status"] == "failed"]
    plan = validation.followup_plan(failed)
    follow = validation.run_campaign(plan, tmp_path / "follow", inputs={"x": 2}, error_pairs=pairs, true_params=truth,
                                     fit_fn=lambda s, seed: fake_campaign_idata(seed), log=lambda *a: None)
    view, attempts = validation.followup_view(recs, follow)
    assert len(view) == len(recs) and [v["scenario"] for v in view] == [r["scenario"] for r in recs]
    assert {v["fit_id"] for v in view} == {r["fit_id"] for r in recs if r["status"] == "completed"} | {f["fit_id"] for f in plan}
    flagged = [r for r in recs if r["status"] == "completed" and not r["diagnostics"]["acceptable"]]
    assert flagged and all(f in view for f in flagged)  # flagged fits kept as they are
    assert len(attempts) == len(recs) + len(follow) and attempts["in_view"].sum() == len(recs)
    assert set(attempts.loc[attempts["attempt"] == 1, "fit_id"]) == {r["fit_id"] for r in recs}  # failures stay
    counts = validation.followup_counts(attempts, planned=3).set_index("scenario")
    assert (counts["datasets_in_view"] == 3).all() and (counts["failed"] == 0).all()
    assert counts["total_attempts"].sum() == len(recs) + len(follow) and counts["followup_attempts"].sum() == len(follow)
    assert counts.loc["half", "flagged"] == 1  # the flagged original fit (MCMC seed 2001) is still flagged
    with pytest.raises(ValueError, match="without a failed original"):
        validation.followup_view(recs, follow + [{**follow[0], "original_fit_id": "half_j01"}])


def test_followup_view_keeps_a_failed_followup_as_failed(tmp_path):
    recs, pairs, truth, _ = _records_with_failures(tmp_path)
    plan = validation.followup_plan([r for r in recs if r["status"] == "failed"])
    follow = validation.run_campaign(plan[:1], tmp_path / "follow", inputs={"x": 2}, error_pairs=pairs,
                                     true_params=truth, fit_fn=lambda s, seed: 1 / 0, log=lambda *a: None)
    view, attempts = validation.followup_view(recs, follow)
    counts = validation.followup_counts(attempts, planned=3).set_index("scenario")
    assert counts["failed"].sum() == 3 and counts["followup_attempts"].sum() == 1  # no automatic second retry


def test_regenerated_dataset_checks_reproduce_records_and_find_nonpositive_radii(tmp_path):
    recs, pairs, truth, _ = _records_with_failures(tmp_path)
    checks = validation.regenerated_dataset_checks(recs, pairs, truth)
    assert checks["realised_reproduced"].all() and (checks["n_r_obs_nonpositive"] == 0).all()
    tampered = [{**recs[0], "realised": {**recs[0]["realised"], "ls_gamma": 0.0}}]
    assert not validation.regenerated_dataset_checks(tampered, pairs, truth)["realised_reproduced"].iloc[0]
    wide = pd.DataFrame({"source_row": [1], "m_err": [0.5], "r_err": [5.0]})  # huge radius errors
    neg = validation.regenerated_dataset_checks(recs[:3], wide, truth)
    assert (neg["n_r_obs_nonpositive"] > 0).any() and (neg["min_r_obs"] <= 0).any()
