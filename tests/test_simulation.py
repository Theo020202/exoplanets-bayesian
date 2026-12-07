"""Tests of the synthetic-data generator (src/exoplanets_bayesian/simulation.py).

Unit tests use ARTIFICIAL uncertainty pairs (FAKE_PAIRS) and write only to
pytest's temporary directories. The last tests check the stored reference
dataset in data/simulated/ against the real sample it was generated from.
"""

import json
import math
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from exoplanets_bayesian import data, simulation
from exoplanets_bayesian.simulation import SimulationConfig

SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "02_generate_synthetic_data.py"
FAKE_PAIRS = pd.DataFrame({"source_row": [101, 102, 103, 104], "m_err": [0.5, 1.0, 2.0, 4.0], "r_err": [0.02, 0.05, 0.1, 0.2]})


def test_reference_defaults():
    c = SimulationConfig()
    assert (c.n_planets, c.alpha, c.gamma, c.sigma, c.seed) == (42, math.log(3), 1.3, 0.3, 42)
    assert (c.r_min, c.r_max, c.m_err_scale, c.r_err_scale) == (1.0, 4.0, 1.0, 1.0)


@pytest.mark.parametrize("kwargs", [
    {"n_planets": 0}, {"n_planets": 2.5}, {"n_planets": True}, {"seed": -1},
    {"sigma": -0.1}, {"alpha": math.nan}, {"gamma": math.inf},
    {"r_min": 0.0}, {"r_min": 4.0, "r_max": 1.0}, {"m_err_scale": 0.0}, {"r_err_scale": -1.0},
])
def test_invalid_configuration_rejected(kwargs):
    with pytest.raises(ValueError):
        SimulationConfig(**kwargs)


@pytest.mark.parametrize("pairs", [FAKE_PAIRS.iloc[:0], FAKE_PAIRS.assign(m_err=0.0), FAKE_PAIRS.assign(r_err=math.nan)])
def test_invalid_error_pairs_rejected(pairs):
    with pytest.raises(ValueError):
        simulation.simulate(SimulationConfig(), pairs)


def test_reproducible_and_seed_dependent():
    a = simulation.simulate(SimulationConfig(), FAKE_PAIRS)
    b = simulation.simulate(SimulationConfig(), FAKE_PAIRS)
    c = simulation.simulate(SimulationConfig(seed=43), FAKE_PAIRS)
    pd.testing.assert_frame_equal(a[0], b[0])
    pd.testing.assert_frame_equal(a[1], b[1])
    assert not np.allclose(a[0]["m_obs"], c[0]["m_obs"])


def test_shapes_alignment_and_positivity():
    obs, truth = simulation.simulate(SimulationConfig(n_planets=1234, r_err_scale=3.0), FAKE_PAIRS)
    assert len(obs) == len(truth) == 1234  # exact count, nothing filtered
    assert list(obs.columns) == list(simulation.OBS_COLUMNS)
    assert list(truth.columns) == list(simulation.TRUTH_COLUMNS)
    assert obs["sim_id"].tolist() == truth["sim_id"].tolist() == list(range(1, 1235))
    assert obs["name"].equals(truth["name"]) and obs["name"].iloc[0] == "SIM-0001"
    assert (truth["m_true"] > 0).all() and (truth["r_true"] > 0).all()
    assert (obs["m_err"] > 0).all() and (obs["r_err"] > 0).all()
    assert truth["r_true"].between(1.0, 4.0).all()
    assert not obs["r_obs"].between(1.0, 4.0).all()  # noisy observed radii are not cut back to [1, 4]
    simulation.validate_synthetic_observations(obs)


def test_error_pairs_preserved_and_scaled():
    obs, truth = simulation.simulate(SimulationConfig(n_planets=500, m_err_scale=2.0, r_err_scale=0.5), FAKE_PAIRS)
    src = FAKE_PAIRS.set_index("source_row")
    assert np.allclose(obs["m_err"], 2.0 * src.loc[truth["error_source_row"], "m_err"].to_numpy())
    assert np.allclose(obs["r_err"], 0.5 * src.loc[truth["error_source_row"], "r_err"].to_numpy())
    assert set(truth["error_source_row"]) == set(FAKE_PAIRS["source_row"])


def test_error_scale_scenarios_are_paired_by_seed():
    # Same seed, different error scales: same truths and pair sources, scaled errors,
    # identical standardized measurement residuals (needed for paired comparisons).
    base_obs, base_truth = simulation.simulate(SimulationConfig(seed=1001), FAKE_PAIRS)
    for s in (0.5, 2.0):
        obs, truth = simulation.simulate(SimulationConfig(seed=1001, m_err_scale=s, r_err_scale=s), FAKE_PAIRS)
        pd.testing.assert_frame_equal(truth, base_truth)
        assert np.allclose(obs["m_err"], s * base_obs["m_err"]) and np.allclose(obs["r_err"], s * base_obs["r_err"])
        for o, t, e in (("m_obs", "m_true", "m_err"), ("r_obs", "r_true", "r_err")):
            z, z_base = (obs[o] - truth[t]) / obs[e], (base_obs[o] - base_truth[t]) / base_obs[e]
            assert np.allclose(z, z_base, rtol=0, atol=1e-10)


def test_negative_observed_masses_retained(tmp_path):
    # small true masses and large errors make negative m_obs common
    config = SimulationConfig(n_planets=200, alpha=math.log(0.5), m_err_scale=3.0)
    obs, truth = simulation.simulate(config, FAKE_PAIRS)
    assert (obs["m_obs"] < 0).sum() > 10 and (truth["m_true"] > 0).all()
    simulation.write_simulation(obs, truth, {"test": "artificial"}, tmp_path)
    loaded = simulation.load_synthetic_observations(tmp_path / simulation.OBS_FILE)
    assert loaded["m_obs"].tolist() == obs["m_obs"].tolist()  # unchanged after write/load


def test_provenance_round_trip_has_no_timestamps():
    c = SimulationConfig(n_planets=7, alpha=0.5, gamma=2.0, sigma=0.1, seed=3, r_min=1.5, r_max=3.0, m_err_scale=2.0, r_err_scale=0.5)
    rec = simulation.provenance(c, data.SAMPLE_PATH, 4) if data.SAMPLE_PATH.exists() else None
    if rec is None:
        pytest.skip("real sample not generated yet")
    assert simulation.config_from_record(rec) == c
    text = json.dumps(rec).lower()
    assert "time" not in text and "date" not in text


def test_zero_scatter_follows_power_law_exactly():
    c = SimulationConfig(n_planets=100, sigma=0.0)
    _, truth = simulation.simulate(c, FAKE_PAIRS)
    assert np.allclose(truth["m_true"], simulation.median_mass(truth["r_true"], c.alpha, c.gamma), rtol=1e-12)


def test_generative_distributions_large_sample():
    """In-memory statistical check of every stage of the model (n = 200,000)."""
    c = SimulationConfig(n_planets=200_000, seed=2024)
    obs, truth = simulation.simulate(c, FAKE_PAIRS)
    ln_r, ln_m = np.log(truth["r_true"]), np.log(truth["m_true"])

    # true radii: log-uniform on [r_min, r_max]
    u = (ln_r - math.log(c.r_min)) / (math.log(c.r_max) - math.log(c.r_min))
    assert stats.kstest(u, "uniform").pvalue > 1e-3

    # ln M_true = alpha + gamma ln R_true + Normal(0, sigma^2)
    fit = stats.linregress(ln_r, ln_m)
    assert fit.slope == pytest.approx(c.gamma, abs=0.01)
    assert fit.intercept == pytest.approx(c.alpha, abs=0.01)
    resid = ln_m - (c.alpha + c.gamma * ln_r)
    assert resid.std() == pytest.approx(c.sigma, rel=0.01)
    assert stats.kstest(resid / c.sigma, "norm").pvalue > 1e-3

    # conditional median vs mean of M_true
    ratio = truth["m_true"] / truth["r_true"] ** c.gamma
    assert np.median(ratio) == pytest.approx(math.exp(c.alpha), rel=0.01)
    assert ratio.mean() == pytest.approx(math.exp(c.alpha + c.sigma**2 / 2), rel=0.01)

    # linear Gaussian measurement noise with the drawn uncertainties
    for o, t, e in (("m_obs", "m_true", "m_err"), ("r_obs", "r_true", "r_err")):
        z = (obs[o] - truth[t]) / obs[e]
        assert abs(z.mean()) < 0.01 and z.std() == pytest.approx(1.0, rel=0.01)
        assert stats.kstest(z, "norm").pvalue > 1e-3


def test_observation_loader_hides_truth(tmp_path):
    obs, truth = simulation.simulate(SimulationConfig(), FAKE_PAIRS)
    simulation.write_simulation(obs, truth, {}, tmp_path)
    loaded = simulation.load_synthetic_observations(tmp_path / simulation.OBS_FILE)
    assert list(loaded.columns) == list(simulation.OBS_COLUMNS)
    assert not {"m_true", "r_true", "error_source_row"} & set(loaded.columns)
    mixed = obs.merge(truth[["sim_id", "m_true"]], on="sim_id")
    mixed.to_csv(tmp_path / "mixed.csv", index=False)
    with pytest.raises(ValueError):
        simulation.load_synthetic_observations(tmp_path / "mixed.csv")


def test_write_refuses_real_data_directories():
    obs, truth = simulation.simulate(SimulationConfig(n_planets=3), FAKE_PAIRS)
    for d in (data.PROCESSED_DIR, data.RAW_DIR):
        with pytest.raises(ValueError, match="real data"):
            simulation.write_simulation(obs, truth, {}, d)


def _real_sample_or_skip():
    if not data.SAMPLE_PATH.exists():
        pytest.skip("real sample not generated yet")
    return data.load_sample()


def test_script_reproducible_bytes(tmp_path):
    _real_sample_or_skip()
    outs = []
    for run in ("a", "b"):
        out = tmp_path / run
        subprocess.run([sys.executable, str(SCRIPT), "--out-dir", str(out)], check=True, capture_output=True)
        outs.append({p.name: p.read_bytes() for p in sorted(out.iterdir())})
    assert outs[0] == outs[1]
    assert sorted(outs[0]) == sorted([simulation.OBS_FILE, simulation.TRUTH_FILE, simulation.CONFIG_FILE])


def test_script_rejects_invalid_configuration(tmp_path):
    r = subprocess.run([sys.executable, str(SCRIPT), "--sigma", "-1", "--out-dir", str(tmp_path / "o")], capture_output=True, text=True)
    assert r.returncode == 1 and "sigma" in r.stderr and not (tmp_path / "o").exists()


def test_stored_reference_dataset_matches_configuration():
    sample = _real_sample_or_skip()
    cfg_path = simulation.SIM_DIR / simulation.CONFIG_FILE
    if not cfg_path.exists():
        pytest.skip("reference synthetic dataset not generated yet")
    cfg = simulation.load_synthetic_config()
    config = simulation.config_from_record(cfg)
    assert config == SimulationConfig()  # the stored dataset is the reference configuration
    assert cfg["measurement_uncertainties"]["source_sha256"] == data.sha256_of(data.SAMPLE_PATH)
    for f, digest in cfg["output_sha256"].items():
        assert data.sha256_of(simulation.SIM_DIR / f) == digest
    obs, truth = simulation.simulate(config, simulation.empirical_error_pairs(sample))
    pd.testing.assert_frame_equal(simulation.load_synthetic_observations(), obs)
    pd.testing.assert_frame_equal(simulation.load_synthetic_truth(), truth)
    # each synthetic uncertainty pair is an actual pair of the real sample
    real = set(zip(sample["source_row"], sample["m_err"], sample["r_err"]))
    assert set(zip(truth["error_source_row"], obs["m_err"], obs["r_err"])) <= real
    assert json.loads(cfg_path.read_text())["description"].startswith("SYNTHETIC")


def test_synthetic_figure_shows_every_planet_unchanged():
    import matplotlib

    matplotlib.use("Agg")
    from exoplanets_bayesian.plotting import plot_synthetic_reference

    c = SimulationConfig(n_planets=60, seed=3)
    obs, truth = simulation.simulate(c, FAKE_PAIRS)
    params = {"alpha": c.alpha, "gamma": c.gamma, "sigma": c.sigma}
    fig = plot_synthetic_reference(obs, truth, params, (c.r_min, c.r_max))
    ax_t, ax_o = fig.axes
    (true_pts,) = [ln for ln in ax_t.get_lines() if ln.get_marker() == "o"]
    assert set(zip(true_pts.get_xdata(), true_pts.get_ydata())) == set(zip(truth["r_true"], truth["m_true"]))
    observed = ax_o.containers[0].lines[0]
    # every observation at its drawn position, negative masses included, nothing clipped
    assert set(zip(observed.get_xdata(), observed.get_ydata())) == set(zip(obs["r_obs"], obs["m_obs"]))
    assert ax_o.get_yscale() == "linear" and ax_o.get_ylim()[0] <= obs["m_obs"].min()
