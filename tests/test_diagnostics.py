"""Tests for src/exoplanets_bayesian/diagnostics.py (artificial chains and planets, no sampling)."""

import arviz as az
import numpy as np
import pandas as pd
import pytest

from exoplanets_bayesian import diagnostics

CHAINS, DRAWS = 4, 500#

#note for myself: assert: if true, runs and doesn't do anything, if not: stops and gives an error

def fake_idata(shift_one_chain=0.0, divergent=0, seed=0):
    """Independent normal draws; optionally one chain shifted and some divergences."""
    rng = np.random.default_rng(seed) #random number generated
    alpha = rng.normal(0, 1, (CHAINS, DRAWS)) #perfect, independent simulated draw of a fake parameter
    alpha[0] += shift_one_chain #shifted chain: simulates stuck chain, one sampler explores different region from other three
    z = rng.normal(0, 1, (CHAINS, DRAWS, 3)) #fake vector parameter, checks that these are handeled correctly as well
    diverging = np.zeros((CHAINS, DRAWS), dtype=bool)
    diverging[-1, :divergent] = True #selects divergent draws
    return az.from_dict( #makes it into a inference data set -> what is actually read out by functions
        posterior={"alpha": alpha, "z": z},
        sample_stats={"diverging": diverging,
                      "tree_depth": np.full((CHAINS, DRAWS), 3),
                      "energy": rng.normal(0, 1, (CHAINS, DRAWS))},
    )


#should pass, no shift or divergence
def test_well_mixed_chains_pass_every_check(): 
    checks = diagnostics.check_convergence(fake_idata(), ["alpha", "z"])
    assert all(checks.values()), checks #if wrong: checks tells the name of the test


def test_a_shifted_chain_fails_r_hat():
    checks = diagnostics.check_convergence(fake_idata(shift_one_chain=3.0), ["alpha"])
    assert not checks["all r_hat < 1.01"]
    assert checks["no divergences"] #tests have to stay seperate!


def test_divergences_are_counted_per_chain():
    stats = diagnostics.sampler_stats(fake_idata(divergent=2))
    assert stats["divergences"] == 2
    assert stats["divergences_per_chain"] == [0, 0, 0, 2] #right chain
    assert stats["max_tree_depth"] == 3 and stats["draws_at_max_tree_depth"] == 0
    assert not diagnostics.check_convergence(fake_idata(divergent=2), ["alpha"])["no divergences"]


def test_worst_case_covers_every_element_and_is_unrounded():
    worst = diagnostics.worst_case(fake_idata(), ["alpha", "z"])
    assert worst.loc["alpha", "n"] == 1 and worst.loc["z", "n"] == 3 #checks dimensions are correctly grouped together
    assert worst.loc["z", "worst_element"].startswith("z[") #specific z is named
    r_hat = worst.loc["alpha", "max_r_hat"] 
    assert r_hat != round(r_hat, 2)#checks that R hat is not rounded (otherwise it is not a good enough criterion, was an error before)


# ---------------------------------------------------------------- 2. posterior predictive check

N_PLANETS = 40          # chains and draws: CHAINS, DRAWS from above
ALPHA, GAMMA, SIGMA = 1.0, 1.5, 0.4      # the "true" population of the artificial planets


def fake_planets(sigma=SIGMA, seed=0):
    """Artificial planets drawn from the model itself, with 20% mass errors."""
    rng = np.random.default_rng(seed)
    r = np.exp(rng.uniform(0, np.log(4), N_PLANETS))
    m_true = np.exp(ALPHA + GAMMA * np.log(r) + sigma * rng.standard_normal(N_PLANETS))
    m_err = 0.2 * m_true
    sample = pd.DataFrame({"m_obs": m_true + m_err * rng.standard_normal(N_PLANETS), "m_err": m_err,
                           "r_obs": r, "r_err": 0.01 * r})
    return sample, m_true


def fake_posterior(sample, m_true, sigma=SIGMA):
    """A posterior that sits exactly at the true values (sigma=None: no-scatter model)."""
    shape = (CHAINS, DRAWS)
    post = {"alpha": np.full(shape, ALPHA), "gamma": np.full(shape, GAMMA),
            "ln_radius_latent": np.broadcast_to(np.log(sample["r_obs"].to_numpy()), shape + (N_PLANETS,)),
            "ln_mass_latent": np.broadcast_to(np.log(m_true), shape + (N_PLANETS,))}
    if sigma is not None:
        post["sigma"] = np.full(shape, sigma)
    return az.from_dict(posterior=post)


def test_draws_merges_chains_and_keeps_planets_last():
    #checks shape
    sample, m_true = fake_planets()
    x = diagnostics.draws(fake_posterior(sample, m_true).posterior, "ln_mass_latent")
    assert x.shape == (CHAINS * DRAWS, N_PLANETS)
    assert np.allclose(x[0], np.log(m_true))         # planets along the second axis


def test_same_planets_scatter_around_the_fitted_true_masses():
    # (a) only adds measurement noise: mean over draws -> true mass, spread -> m_err
    #checks that (a) works out
    sample, m_true = fake_planets()
    m_rep = diagnostics.replicate_same_planets(fake_posterior(sample, m_true), sample, seed=1)
    assert m_rep.shape == (CHAINS * DRAWS, N_PLANETS)
    m_err = sample["m_err"].to_numpy()
    assert np.all(np.abs(m_rep.mean(axis=0) - m_true) < 5 * m_err / np.sqrt(len(m_rep)))
    assert np.allclose(m_rep.std(axis=0) / m_err, 1, atol=0.1)


def test_without_sigma_new_planets_lie_on_the_relation():
    # no "sigma" in the posterior -> sigma = 0; with tiny errors the masses lie on the relation
    #checks works for new planets without intrinsic scatter
    sample, m_true = fake_planets()
    sample["m_err"] = 1e-9
    m_rep = diagnostics.replicate_new_planets(fake_posterior(sample, m_true, sigma=None), sample, seed=1)
    relation = np.exp(ALPHA + GAMMA * np.log(sample["r_obs"].to_numpy()))
    assert np.allclose(m_rep, relation)


def test_statistics_by_hand():
    #checks some special cases
    sample = pd.DataFrame({"m_obs": [0.0, 0.0], "m_err": [1.0, 2.0], "r_obs": [1.0, np.e]})
    t = diagnostics.test_statistics(np.array([-1.0, 4.0]), sample, alpha=0.0, gamma=1.0)
    # relation: e^0 * 1 = 1 and e^0 * e = e
    assert t.loc[0, "mean mass"] == 1.5 and t.loc[0, "max mass"] == 4.0
    assert t.loc[0, "negative masses"] == 1
    assert np.isclose(t.loc[0, "sd of masses"], np.std([-1, 4], ddof=1))
    assert np.isclose(t.loc[0, "chi2 around relation"], (-1 - 1) ** 2 + ((4 - np.e) / 2) ** 2)


def test_model_of_the_data_passes():
    # replicating with the model that generated the data: no extreme p-value
    sample, m_true = fake_planets()
    idata = fake_posterior(sample, m_true)
    m_rep = diagnostics.replicate_new_planets(idata, sample, seed=1)
    _, _, p = diagnostics.p_values(m_rep, sample, diagnostics.draws(idata.posterior, "alpha"), diagnostics.draws(idata.posterior, "gamma"))
    assert list(p.index) == diagnostics.STATISTICS
    # with 20% errors no mass is negative: 0 >= 0 in every draw gives p = 1 (a tie, not a misfit)
    p = p.drop("negative masses")
    assert ((p > 0.01) & (p < 0.99)).all(), p


def test_missing_scatter_is_detected_by_chi2():
    # data with intrinsic scatter, replicated without it: chi2 p-value ~ 0
    # so scatter and no scatter don't get mixed up
    sample, m_true = fake_planets(sigma=SIGMA)
    idata = fake_posterior(sample, m_true, sigma=None)
    m_rep = diagnostics.replicate_new_planets(idata, sample, seed=1)
    _, _, p = diagnostics.p_values(m_rep, sample, diagnostics.draws(idata.posterior, "alpha"), diagnostics.draws(idata.posterior, "gamma"))
    assert p["chi2 around relation"] < 0.01, p


def test_predictive_intervals_mark_planets_inside_and_outside():
    # checks 90% interval works
    sample, m_true = fake_planets()
    m_rep = diagnostics.replicate_same_planets(fake_posterior(sample, m_true), sample, seed=1)
    table = diagnostics.predictive_intervals(m_rep, sample, level=0.9)
    assert (table["lower"] < table["median"]).all() and (table["median"] < table["upper"]).all()
    # move one planet far outside its interval
    far = sample.copy()
    far.loc[0, "m_obs"] = table.loc[0, "upper"] + 100
    assert not diagnostics.predictive_intervals(m_rep, far, level=0.9).loc[0, "inside"]
    # a planet exactly at its median is inside
    at_median = sample.copy()
    at_median.loc[1, "m_obs"] = table.loc[1, "median"]
    assert diagnostics.predictive_intervals(m_rep, at_median, level=0.9).loc[1, "inside"]


# ---------------------------------------------------------------- 3. sensitivity

def fake_fit(sample, seed=0):
    """A fake fit of the model with scatter: random draws around ALPHA, GAMMA, SIGMA, no divergences."""
    rng = np.random.default_rng(seed)
    shape, n = (CHAINS, DRAWS), len(sample)
    alpha, gamma = rng.normal(ALPHA, 0.1, shape), rng.normal(GAMMA, 0.1, shape)
    sigma = np.abs(rng.normal(SIGMA, 0.05, shape))
    ln_r = np.log(sample["r_obs"].to_numpy()) + rng.normal(0, 0.01, shape + (n,))
    z = rng.normal(0, 1, shape + (n,))
    return az.from_dict(
        posterior={"alpha": alpha, "gamma": gamma, "sigma": sigma, "ln_radius_latent": ln_r, "z": z,
                   "ln_mass_latent": alpha[..., None] + gamma[..., None] * ln_r + sigma[..., None] * z},
        sample_stats={"diverging": np.zeros(shape, dtype=bool), "tree_depth": np.full(shape, 3),
                      "energy": rng.normal(0, 1, shape)},
    )


def test_radius_subset_is_inclusive_and_renumbered():
    sample = pd.DataFrame({"r_obs": [0.99, 1.0, 2.5, 4.0, 4.01], "m_obs": [1, 2, 3, 4, 5]})
    sub = diagnostics.radius_subset(sample, 1.0, 4.0)
    assert sub["r_obs"].tolist() == [1.0, 2.5, 4.0]     # both edges included, like the data selection
    assert sub.index.tolist() == [0, 1, 2]              # the models use row positions


def test_shifts_and_widths_by_hand():
    table = pd.DataFrame({"gamma mean": [1.0, 1.25], "gamma sd": [0.5, 1.0]}, index=["default", "variant"])
    out = diagnostics.add_shifts(table, "default", ["gamma"])
    assert out.loc["variant", "gamma shift"] == 0.5     # (1.25 - 1.0) / 0.5
    assert out.loc["variant", "gamma width"] == 2.0     # 1.0 / 0.5
    assert out.loc["default", "gamma shift"] == 0 and out.loc["default", "gamma width"] == 1
    assert "gamma shift" not in table                   # the input table is not changed


def test_posterior_summary_of_a_fake_fit():
    sample, _ = fake_planets()
    idata = fake_fit(sample)
    row = diagnostics.posterior_summary(idata, sample, ["alpha", "gamma", "sigma"],
                                        ["ln_radius_latent", "z", "ln_mass_latent"], seed=1)
    assert row["planets"] == N_PLANETS and row["divergences"] == 0
    assert abs(row["gamma mean"] - GAMMA) < 0.02 and abs(row["gamma sd"] - 0.1) < 0.01
    assert row["gamma 5%"] < row["gamma mean"] < row["gamma 95%"]
    # median mass at 2 R_earth, by hand
    a, g = diagnostics.draws(idata.posterior, "alpha"), diagnostics.draws(idata.posterior, "gamma")
    assert np.isclose(row["M(2 R_E)"], np.median(np.exp(a + g * np.log(2))))
    assert row["max r_hat"] < 1.01 and 0 <= row["chi2 p"] <= 1


def test_prior_variants_are_valid_and_change_the_model():
    from exoplanets_bayesian import models
    sample, _ = fake_planets()
    default = models.build_model(sample)
    point = default.initial_point()
    point["sigma_log__"] = np.log(0.3)
    logp = default.compile_logp()(point)
    for label, priors in diagnostics.PRIOR_VARIANTS.items():
        assert set(priors) <= set(models.PRIORS), label          # no misspelled prior names
        changed = models.build_model(sample, priors=priors).compile_logp()(point)
        assert not np.isclose(changed, logp), label              # the variant really changes the prior
    assert np.isclose(models.build_model(sample, priors={}).compile_logp()(point), logp)   # no change: same model
    with pytest.raises(ValueError):
        models.build_model(sample, priors={"sigma_sd": 1.0})     # misspelled: an error, not silently ignored


# ---------------------------------------------------------------- 4. comparison with Wolfgang et al. (2016)

def test_mass_moments_match_a_simulated_lognormal():
    # one parameter draw: the formulas must agree with a large sample of log-normal true masses
    alpha, gamma, sigma, radius = np.array([1.0]), np.array([1.5]), np.array([0.3]), np.array([2.0])
    median, mean, sd = diagnostics.mass_moments(alpha, gamma, sigma, radius)
    rng = np.random.default_rng(0)
    m = np.exp(1.0 + 1.5 * np.log(2.0) + 0.3 * rng.standard_normal(1_000_000))
    assert np.isclose(median[0, 0], np.median(m), rtol=0.01)
    assert np.isclose(mean[0, 0], m.mean(), rtol=0.01)
    assert np.isclose(sd[0, 0], m.std(), rtol=0.01)


def test_without_scatter_mean_equals_median_and_sd_is_zero():
    median, mean, sd = diagnostics.mass_moments([0.5, 1.0], [1.2, 1.6], [0.0, 0.0], [1.0, 2.0, 4.0])
    assert median.shape == (2, 3)                      # (draws, radii)
    assert np.allclose(mean, median) and np.allclose(sd, 0)


def test_single_planet_range_contains_the_right_fraction():
    # a fixed relation with scatter 0.3: the 90% range is exp(mu -/+ 1.645 * 0.3)
    n = 4000
    lower, upper = diagnostics.single_planet_range(np.full(n, 1.0), np.full(n, 1.5), np.full(n, 0.3),
                                                   [1.0, 2.0], level=0.9, seed=0)
    mu = 1.0 + 1.5 * np.log([1.0, 2.0])
    assert np.allclose(np.log(lower), mu - 1.645 * 0.3, atol=0.02)
    assert np.allclose(np.log(upper), mu + 1.645 * 0.3, atol=0.02)
