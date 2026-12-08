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


def test_campaign_figures_plot_the_summary_values():
    import matplotlib

    matplotlib.use("Agg")
    from exoplanets_bayesian import plotting

    acc, comp = fake_campaign_summary(), fake_campaign_summary(shift=0.001)
    fig = plotting.plot_campaign_errors(acc)
    for ax, p in zip(fig.axes, ("alpha", "gamma", "sigma")):
        y = ax.containers[0].lines[0].get_ydata()
        assert np.allclose(y, acc[acc.parameter == p]["mean_error"])
        assert [t.get_text() for t in ax.get_xticklabels()][0].endswith("n=28")
    fig = plotting.plot_campaign_inclusion(acc, comp)
    ax = fig.axes[0]
    assert np.allclose(ax.containers[0].lines[0].get_ydata(), acc[acc.parameter == "alpha"]["inclusion"])
    assert np.allclose(ax.containers[1].lines[0].get_ydata(), comp[comp.parameter == "alpha"]["inclusion"])
    assert any(line.get_ydata()[0] == 0.9 for line in ax.get_lines() if line.get_linestyle() == "--")
    assert {t.get_text() for t in ax.texts} >= {"28/28", "28/29", "27/29"}
    fig = plotting.plot_campaign_widths(acc, comp)
    assert np.allclose(fig.axes[2].containers[0].lines[0].get_ydata(), acc[acc.parameter == "sigma"]["mean_width"])
