"""PyMC model of the mass-radius relation (Person 2).

Hierarchical model, natural logarithms, Earth units. Normal(mean, sd) is
written with the standard deviation, as in PyMC::

    ln R_true,i ~ Normal(ln 2, 0.5)                             # true radii
    ln M_true,i ~ Normal(alpha + gamma * ln R_true,i, sigma)    # population
    m_obs,i     ~ Normal(M_true,i, m_err,i)                     # mass measurement, linear
    r_obs,i     ~ Normal(R_true,i, r_err,i)                     # radius measurement, linear

    alpha ~ Normal(0.5, 1),  gamma ~ Normal(1.5, 0.75),  sigma ~ HalfNormal(0.5)

exp(alpha) * R^gamma is the conditional median true mass. To sample the
posterior, the true masses use a non-centered parametrization (sampled
coordinate z, with ln M = mu + sigma * z) and the true radii a centered one
(sampled coordinate ln R).

Two uses: fit all planets (fit_model(sample)) to infer alpha, gamma and sigma,
or hold out the masses of some planets for cross-validation (below).
build_no_scatter_model / fit_no_scatter_model are the same model with sigma
fixed to zero, the comparison model of the cross-validation.

Held-out evaluation (for cross-validation): the model is fitted with the mass
measurements of the training planets only, while the radius measurements of
all planets are kept. Held-out masses never enter the fit; their latent true
masses are then drawn from the population given the posterior and their
radii, so predictions include parameter uncertainty (alpha, gamma, sigma),
intrinsic scatter and radius uncertainty. predict_heldout adds the mass measurement error.

``sample`` is a table with the columns of ``data.load_sample()``: ``m_obs``,
``m_err`` (M_earth), ``r_obs``, ``r_err`` (R_earth). Indices are positions
(0-based rows) in that table.
"""

from __future__ import annotations

import json

import arviz as az
import numpy as np
import pandas as pd
import pymc as pm

COLUMNS = ("m_obs", "m_err", "r_obs", "r_err")

# NUTS target acceptance rate for both models. PyMC's default 0.8 gave one divergence in the
# full-sample fit; 0.95 (smaller steps) gives none, with the same posterior.
TARGET_ACCEPT = 0.95

# Prior settings, checked with scripts/03_prior_predictive_check.py
PRIORS = {
    "alpha_mu": 0.5, "alpha_sigma": 1.0,      # median mass at 1 R_earth: 0.2-12 M_earth (95%)
    "gamma_mu": 1.5, "gamma_sigma": 0.75,     # 95% between 0 and 3 (3 = constant density)
    "sigma_scale": 0.5,                       # scatter factor exp(sigma) below ~2.7 (95%)
    "ln_r_mu": float(np.log(2.0)), "ln_r_sigma": 0.5,  # selection range 1-4 R_earth, no hard cut
}


def _arrays(sample: pd.DataFrame) -> dict[str, np.ndarray]:
    return {c: sample[c].to_numpy(dtype=float) for c in COLUMNS}


def _indices(idx, n: int, name: str) -> np.ndarray:
    """Valid planet positions: all planets if idx is None, else idx checked (non-empty, integers in 0..n-1, no duplicates)."""
    if idx is None:
        return np.arange(n)
    idx = np.asarray(idx).ravel()
    if idx.size == 0:
        raise ValueError(f"{name} is empty")
    if not np.issubdtype(idx.dtype, np.integer):
        raise ValueError(f"{name} must contain integer positions, got {idx.dtype}")
    if idx.min() < 0 or idx.max() >= n:
        raise ValueError(f"{name} has positions outside 0..{n - 1}")
    if np.unique(idx).size != idx.size:
        raise ValueError(f"{name} contains duplicates")
    return idx


def _ln_radius_start(r_obs: np.ndarray, ln_r_mu: float) -> np.ndarray:
    """Starting values of ln R_true: the measured radius, or the prior centre where it is <= 0.

    Simulated data with large radius errors can contain measured radii <= 0. The model handles
    them (the radius measurement is linear), only their logarithm cannot be a starting value.
    """
    positive = r_obs > 0
    return np.where(positive, np.log(np.where(positive, r_obs, 1.0)), ln_r_mu)


def _priors(priors) -> dict:
    """PRIORS with the given entries replaced (used for the prior sensitivity check)."""
    unknown = set(priors or {}) - set(PRIORS)
    if unknown:
        raise ValueError(f"unknown prior settings {sorted(unknown)}; allowed: {sorted(PRIORS)}")
    return {**PRIORS, **(priors or {})}


def build_model(sample: pd.DataFrame, train_idx=None, *, priors=None) -> pm.Model:
    """Build the model. Only the masses of ``train_idx`` (default: all planets) enter the likelihood.

    ``priors``: optional dict replacing some entries of PRIORS, e.g. ``{"sigma_scale": 1.0}``.
    """
    arr = _arrays(sample)
    n = len(sample)
    train = _indices(train_idx, n, "train_idx")
    p = _priors(priors)

    with pm.Model(coords={"planet": np.arange(n), "train": train}) as model:
        alpha = pm.Normal("alpha", mu=p["alpha_mu"], sigma=p["alpha_sigma"])
        gamma = pm.Normal("gamma", mu=p["gamma_mu"], sigma=p["gamma_sigma"])
        sigma = pm.HalfNormal("sigma", sigma=p["sigma_scale"])

        # centre the chains' random starting points (PyMC jitters each start by up to +-1 in ln R)
        # on the measured radii; the radius errors are only a few percent
        ln_radius = pm.Normal("ln_radius_latent", mu=p["ln_r_mu"], sigma=p["ln_r_sigma"],
                              dims="planet", initval=_ln_radius_start(arr["r_obs"], p["ln_r_mu"]))
        mu = alpha + gamma * ln_radius
        z = pm.Normal("z", mu=0, sigma=1, dims="planet")
        ln_mass = pm.Deterministic("ln_mass_latent", mu + sigma * z, dims="planet")

        pm.Normal("radius_obs", mu=pm.math.exp(ln_radius), sigma=arr["r_err"], observed=arr["r_obs"], dims="planet")
        pm.Normal("mass_obs", mu=pm.math.exp(ln_mass[train]), sigma=arr["m_err"][train],
                  observed=arr["m_obs"][train], dims="train")
    return model


def build_no_scatter_model(sample: pd.DataFrame, train_idx=None) -> pm.Model:
    """Build the mass-radius model with sigma fixed to zero."""
    arr = _arrays(sample)
    n = len(sample)
    train = _indices(train_idx, n, "train_idx")

    with pm.Model(coords={"planet": np.arange(n), "train": train}) as model:
        alpha = pm.Normal(
            "alpha",
            mu=PRIORS["alpha_mu"],
            sigma=PRIORS["alpha_sigma"],
        )
        gamma = pm.Normal(
            "gamma",
            mu=PRIORS["gamma_mu"],
            sigma=PRIORS["gamma_sigma"],
        )

        ln_radius = pm.Normal(
            "ln_radius_latent",
            mu=PRIORS["ln_r_mu"],
            sigma=PRIORS["ln_r_sigma"],
            dims="planet",
            initval=_ln_radius_start(arr["r_obs"], PRIORS["ln_r_mu"]),
        )

        ln_mass = pm.Deterministic(
            "ln_mass_latent",
            alpha + gamma * ln_radius,
            dims="planet",
        )

        pm.Normal(
            "radius_obs",
            mu=pm.math.exp(ln_radius),
            sigma=arr["r_err"],
            observed=arr["r_obs"],
            dims="planet",
        )

        pm.Normal(
            "mass_obs",
            mu=pm.math.exp(ln_mass[train]),
            sigma=arr["m_err"][train],
            observed=arr["m_obs"][train],
            dims="train",
        )

    return model


def fit_model(sample: pd.DataFrame, train_idx=None, *,
              draws: int = 1000, tune: int = 1000, chains: int = 4, random_seed=None, priors=None,
              target_accept: float = TARGET_ACCEPT, **sample_kwargs) -> az.InferenceData:
    """Fit the model with NUTS. The training positions are stored in ``idata.posterior.attrs``.

    Divergences are not checked here; look at ``idata.sample_stats["diverging"]`` for every fit.
    ``priors``: optional dict replacing some entries of PRIORS (see build_model).
    """
    model = build_model(sample, train_idx, priors=priors)
    with model:
        idata = pm.sample(draws=draws, tune=tune, chains=chains, random_seed=random_seed,
                          target_accept=target_accept, **sample_kwargs)
    train = _indices(train_idx, len(sample), "train_idx")
    idata.posterior.attrs["train_idx"] = json.dumps(train.tolist())
    return idata


def fit_no_scatter_model(
    sample: pd.DataFrame,
    train_idx=None,
    *,
    draws: int = 1000,
    tune: int = 1000,
    chains: int = 4,
    random_seed=None,
    target_accept: float = TARGET_ACCEPT,
    **sample_kwargs,
) -> az.InferenceData:
    """Fit the mass-radius model without intrinsic scatter."""
    model = build_no_scatter_model(sample, train_idx)

    with model:
        idata = pm.sample(
            draws=draws,
            tune=tune,
            chains=chains,
            random_seed=random_seed,
            target_accept=target_accept,
            **sample_kwargs,
        )

    train = _indices(train_idx, len(sample), "train_idx")
    idata.posterior.attrs["train_idx"] = json.dumps(train.tolist())
    return idata


def predict_heldout(idata: az.InferenceData, sample: pd.DataFrame, test_idx, random_seed=None) -> np.ndarray:
    """Posterior predictive draws of the observed masses of held-out planets.

    Returns an array of shape (chains * draws, len(test_idx)), columns in the
    order of ``test_idx``. Includes parameter uncertainty, intrinsic scatter, radius
    uncertainty (via the latent radii) and the reported mass measurement error.

    For a log predictive density, do not use a density estimate on these draws:
    take the log of the mean over draws of Normal(m_obs | exp(ln_mass_latent), m_err)
    (not the mean of the log densities).
    """
    n = len(sample)
    test = _indices(test_idx, n, "test_idx")
    if "train_idx" not in idata.posterior.attrs:
        raise ValueError("idata has no train_idx; fit it with fit_model so held-out planets can be checked")
    train = set(json.loads(idata.posterior.attrs["train_idx"]))
    leaked = sorted(train.intersection(test.tolist()))
    if leaked:
        raise ValueError(f"test planets {leaked} were part of the fit (train_idx); their masses are not held out")
    fitted_r_obs = idata.observed_data["radius_obs"].values
    if fitted_r_obs.shape != (n,) or not np.array_equal(fitted_r_obs, sample["r_obs"].to_numpy(dtype=float)):
        raise ValueError("idata was fitted on a different sample, or the rows are in a different order")

    ln_mass = idata.posterior["ln_mass_latent"].values          # (chain, draw, planet)
    m_true = np.exp(ln_mass.reshape(-1, n)[:, test])
    m_err = sample["m_err"].to_numpy(dtype=float)[test]
    rng = np.random.default_rng(random_seed)
    return m_true + m_err * rng.standard_normal(m_true.shape)


def predict_heldout_true_mass(
    idata: az.InferenceData,
    sample: pd.DataFrame,
    test_idx,
) -> np.ndarray:
    """Posterior draws of true masses for held-out planets, without measurement noise."""
    n = len(sample)
    test = _indices(test_idx, n, "test_idx")
    if "train_idx" not in idata.posterior.attrs:
        raise ValueError("idata has no train_idx; fit it with fit_model so held-out planets can be checked")
    train = set(json.loads(idata.posterior.attrs["train_idx"]))
    leaked = sorted(train.intersection(test.tolist()))
    if leaked:
        raise ValueError(f"test planets {leaked} were part of the fit (train_idx); their masses are not held out")
    fitted_r_obs = idata.observed_data["radius_obs"].values
    if fitted_r_obs.shape != (n,) or not np.array_equal(fitted_r_obs, sample["r_obs"].to_numpy(dtype=float)):
        raise ValueError("idata was fitted on a different sample, or the rows are in a different order")

    ln_mass = idata.posterior["ln_mass_latent"].values          # (chain, draw, planet)
    return np.exp(ln_mass.reshape(-1, n)[:, test])


def predict_heldout_no_scatter(
    idata: az.InferenceData,
    sample: pd.DataFrame,
    test_idx,
    random_seed=None,
) -> np.ndarray:
    """Posterior predictive draws without intrinsic scatter."""
    m_true = predict_heldout_true_mass_no_scatter(idata, sample, test_idx)
    test = _indices(test_idx, len(sample), "test_idx")
    m_err = sample["m_err"].to_numpy(dtype=float)[test]
    rng = np.random.default_rng(random_seed)
    return m_true + m_err * rng.standard_normal(m_true.shape)


def predict_heldout_true_mass_no_scatter(
    idata: az.InferenceData,
    sample: pd.DataFrame,
    test_idx,
) -> np.ndarray:
    """Posterior draws of true masses without intrinsic scatter or measurement noise."""
    n = len(sample)
    test = _indices(test_idx, n, "test_idx")

    if "train_idx" not in idata.posterior.attrs:
        raise ValueError(
            "idata has no train_idx; fit it with fit_no_scatter_model"
        )

    train = set(json.loads(idata.posterior.attrs["train_idx"]))
    leaked = sorted(train.intersection(test.tolist()))
    if leaked:
        raise ValueError(
            f"test planets {leaked} were part of the fit"
        )

    fitted_r_obs = idata.observed_data["radius_obs"].values
    expected_r_obs = sample["r_obs"].to_numpy(dtype=float)
    if fitted_r_obs.shape != (n,) or not np.array_equal(
        fitted_r_obs, expected_r_obs
    ):
        raise ValueError(
            "idata was fitted on a different sample, "
            "or the rows are in a different order"
        )

    ln_mass = idata.posterior["ln_mass_latent"].values
    return np.exp(ln_mass.reshape(-1, n)[:, test])