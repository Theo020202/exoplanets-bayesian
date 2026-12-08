"""Tests for src/exoplanets_bayesian/models.py (synthetic planets only)."""

import numpy as np
import pandas as pd
import pytest
from scipy import stats

from exoplanets_bayesian import models

TRAIN = [0, 1, 2, 4, 5, 7, 8, 10]   # non-contiguous on purpose
TEST = [3, 6, 9, 11]


def fake_sample(n=12, seed=0):
    rng = np.random.default_rng(seed)
    r_true = np.exp(rng.uniform(0, np.log(4), n))
    m_true = np.exp(1.0 + 1.3 * np.log(r_true) + rng.normal(0, 0.3, n))
    m_err, r_err = 0.35 * m_true, 0.03 * r_true
    return pd.DataFrame({"m_obs": m_true + rng.normal(0, m_err), "m_err": m_err,
                         "r_obs": r_true + rng.normal(0, r_err), "r_err": r_err})


def random_point(n, rng):
    """A random parameter point in the model's sampling coordinates."""
    return {"alpha": rng.normal(0.5, 1), "gamma": rng.normal(1.5, 0.75),
            "sigma_log__": np.log(rng.uniform(0.05, 1.0)),
            "ln_radius_latent": rng.normal(np.log(2), 0.5, n), "z": rng.normal(0, 1, n)}


def logp_by_hand(sample, train, p):
    """The model's log density written out from the specification in the docstring (no Jacobian)."""
    sigma = np.exp(p["sigma_log__"])
    ln_r, z = p["ln_radius_latent"], p["z"]
    ln_m = p["alpha"] + p["gamma"] * ln_r + sigma * z
    return (stats.norm.logpdf(p["alpha"], 0.5, 1)
            + stats.norm.logpdf(p["gamma"], 1.5, 0.75)
            + stats.halfnorm.logpdf(sigma, scale=0.5)
            + stats.norm.logpdf(ln_r, np.log(2), 0.5).sum()
            + stats.norm.logpdf(z, 0, 1).sum()
            + stats.norm.logpdf(sample["r_obs"], np.exp(ln_r), sample["r_err"]).sum()
            + stats.norm.logpdf(sample["m_obs"].to_numpy()[train], np.exp(ln_m)[train],
                                sample["m_err"].to_numpy()[train]).sum())


@pytest.fixture(scope="module")
def small_fit():
    sample = fake_sample()
    idata = models.fit_model(sample, TRAIN, draws=150, tune=150, chains=2, cores=1,
                             random_seed=1, progressbar=False)
    return sample, idata


def test_log_density_matches_the_specification():
    sample = fake_sample()
    logp = models.build_model(sample, TRAIN).compile_logp(jacobian=False)
    rng = np.random.default_rng(3)
    for _ in range(10):
        p = random_point(len(sample), rng)
        assert np.isclose(logp(p), logp_by_hand(sample, TRAIN, p), rtol=1e-8)


@pytest.mark.parametrize("build", [models.build_model, models.build_no_scatter_model])
def test_measured_radius_not_positive_gives_a_valid_start(build):
    """Simulated data can have r_obs <= 0; the start must stay finite, the others unchanged."""
    sample = fake_sample()
    sample.loc[2, "r_obs"], sample.loc[5, "r_obs"] = -0.1, 0.0
    model = build(sample)
    start = model.initial_point()
    expected = np.log(sample["r_obs"].to_numpy().clip(min=1e-300))
    expected[[2, 5]] = models.PRIORS["ln_r_mu"]
    assert np.allclose(start["ln_radius_latent"], expected)
    assert np.isfinite(model.compile_logp()(start))


def test_heldout_data_do_not_change_the_log_density():
    sample = fake_sample()
    changed = sample.copy()
    changed.loc[TEST, "m_obs"] = [np.nan, -50.0, 1e3, 0.0]   # held-out masses only
    changed.loc[TEST, "m_err"] = [1e-9, 1e6, 3.0, 0.1]
    logp_a = models.build_model(sample, TRAIN).compile_logp()
    logp_b = models.build_model(changed, TRAIN).compile_logp()
    rng = np.random.default_rng(4)
    for _ in range(5):
        p = random_point(len(sample), rng)
        assert logp_a(p) == logp_b(p)


def test_heldout_z_follow_the_prior(small_fit):
    # held-out planets have no mass data, so their standardized deviations stay N(0, 1)
    _, idata = small_fit
    z = idata.posterior["z"].values.reshape(-1, 12)[:, TEST]
    assert np.all(np.abs(z.mean(axis=0)) < 0.3)
    assert np.all((z.std(axis=0) > 0.75) & (z.std(axis=0) < 1.25))


def test_predictions_are_true_mass_plus_measurement_error(small_fit):
    sample, idata = small_fit
    pred = models.predict_heldout(idata, sample, TEST, random_seed=7)
    m_true = np.exp(idata.posterior["ln_mass_latent"].values.reshape(-1, 12)[:, TEST])
    noise = np.random.default_rng(7).standard_normal(m_true.shape)
    expected = m_true + sample["m_err"].to_numpy()[TEST] * noise
    assert pred.shape == (2 * 150, len(TEST))
    assert np.allclose(pred, expected)


def test_results_follow_the_given_test_order(small_fit):
    sample, idata = small_fit
    exact = sample.copy()
    exact.loc[TEST, "m_err"] = 1e-12   # held-out errors are not part of the fit
    a = models.predict_heldout(idata, exact, [11, 3], random_seed=3)
    b = models.predict_heldout(idata, exact, [3, 11], random_seed=3)
    assert np.allclose(a, b[:, ::-1])


@pytest.mark.parametrize("idx", [[0, 0], [-1], [99], [1.5, 2.2]])
def test_invalid_train_indices_rejected(idx):
    with pytest.raises(ValueError):
        models.build_model(fake_sample(), train_idx=idx)


@pytest.mark.parametrize("idx", [[], np.setdiff1d(np.arange(3), np.arange(3))])
def test_empty_train_indices_rejected(idx):
    with pytest.raises(ValueError, match="is empty"):
        models.build_model(fake_sample(), train_idx=idx)


def test_training_planets_cannot_be_used_as_test(small_fit):
    sample, idata = small_fit
    with pytest.raises(ValueError, match="were part of the fit"):
        models.predict_heldout(idata, sample, [0, 3])


def test_idata_without_train_idx_rejected(small_fit):
    sample, idata = small_fit
    stripped = idata.copy()
    del stripped.posterior.attrs["train_idx"]
    with pytest.raises(ValueError, match="no train_idx"):
        models.predict_heldout(stripped, sample, [3])


def test_reordered_sample_rejected(small_fit):
    sample, idata = small_fit
    with pytest.raises(ValueError, match="different sample"):
        models.predict_heldout(idata, sample.iloc[::-1].reset_index(drop=True), [3])


def test_no_scatter_model_has_no_intrinsic_scatter():
    model = models.build_no_scatter_model(fake_sample(), TRAIN)

    assert "sigma" not in model.named_vars
    assert "z" not in model.named_vars
    assert "ln_mass_latent" in model.named_vars


def test_no_scatter_heldout_data_do_not_change_log_density():
    sample = fake_sample()
    changed = sample.copy()
    changed.loc[TEST, "m_obs"] = [np.nan, -50.0, 1e3, 0.0]
    changed.loc[TEST, "m_err"] = [1e-9, 1e6, 3.0, 0.1]

    logp_a = models.build_no_scatter_model(sample, TRAIN).compile_logp()
    logp_b = models.build_no_scatter_model(changed, TRAIN).compile_logp()

    rng = np.random.default_rng(4)

    point = {
        "alpha": rng.normal(0.5, 1),
        "gamma": rng.normal(1.5, 0.75),
        "ln_radius_latent": rng.normal(np.log(2), 0.5, len(sample)),
    }

    assert logp_a(point) == logp_b(point)


@pytest.fixture(scope="module")
def small_no_scatter_fit():
    sample = fake_sample()
    idata = models.fit_no_scatter_model(
        sample,
        TRAIN,
        draws=150,
        tune=150,
        chains=2,
        cores=1,
        random_seed=1,
        progressbar=False,
    )
    return sample, idata


def test_no_scatter_predictions_have_correct_shape(small_no_scatter_fit):
    sample, idata = small_no_scatter_fit
    pred = models.predict_heldout_no_scatter(idata, sample, TEST, random_seed=7)

    assert pred.shape == (2 * 150, len(TEST))
    assert np.isfinite(pred).all()


def test_no_scatter_predictions_follow_deterministic_mass_relation(
    small_no_scatter_fit,
):
    sample, idata = small_no_scatter_fit
    pred = models.predict_heldout_no_scatter(idata, sample, TEST, random_seed=7)

    posterior = idata.posterior
    alpha = posterior["alpha"].values.reshape(-1)
    gamma = posterior["gamma"].values.reshape(-1)
    ln_radius = posterior["ln_radius_latent"].values.reshape(-1, 12)
    m_true = np.exp(alpha[:, None] + gamma[:, None] * ln_radius[:, TEST])

    noise = np.random.default_rng(7).standard_normal(m_true.shape)
    expected = m_true + sample["m_err"].to_numpy()[TEST] * noise

    assert np.allclose(pred, expected)