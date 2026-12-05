"""Model checks for the NUTS fits: convergence, posterior predictive check, sensitivity, literature.


1. Check convergence: divergences, R-hat, trace plots and ESS

    divergences   0        no region of the posterior the sampler cannot explore
    R-hat         < 1.01   between-chain and within-chain variance agree -> lecture value
    ESS bulk      > 400    enough draws for means and medians (100 per chain)
    ESS tail      > 400    enough draws for the 5% and 95% quantiles, i.e. the
                           prediction intervals used in the cross-validation
                           for ESS, the lecture mentioned it should be higher than O(100)

The numbers come from az.summary(..., round_to="none"). Always unrounded

    mcse_mean           ~ sd / sqrt(ess_bulk), Monte Carlo error of the posterior
                        mean; must be small compared with sd (the posterior uncertainty)

2. Posterior predictive check

for every posterior draw, simulate a replicated data set of 42 observed
masses (same radii, same mass errors), then compare it with the real data using
test statistics T. The posterior predictive p-value is

    p = P(T(m_rep) >= T(m_obs))

Values btw. 0.05 and 0.95 are fine, best around 0.5

Two ways to replicate the data in the hierarchical model:

    (a) same planets   each planet keeps its fitted true mass (ln_mass_latent);
                       only new measurement noise is drawn. This checks the
                       measurement model (error bars, outliers, bugs). It passes
                       almost by construction, because the true masses were
                       fitted to these same measurements.
    (b) new planets    a new true mass is drawn from the population,
                       ln M = alpha + gamma ln R_true + sigma z_new, then
                       measurement noise is added. This checks the population
                       model: the power law and the intrinsic scatter sigma.

Test statistics (observed masses in Earth masses):

    mean mass              overall mass level
    sd of masses           overall spread
    max mass               the heaviest planets
    negative masses        the low end and the measurement errors
    chi2 around relation   sum_i ((m_i - e^alpha r_i^gamma) / m_err_i)^2, how far
                           the planets lie from the median relation in units of
                           their errors. Without intrinsic scatter about 42 (one
                           per planet); more means the scatter is real.

3. Sensitivity: do the results depend on the priors or on the radius range?

The model with scatter is fitted again for every variant (PRIOR_VARIANTS: one
prior changed at a time; RADIUS_RANGES: the sample filtered to a narrower
range), and alpha, gamma, sigma are compared with the reference fit:

    shift   (mean_variant - mean_reference) / sd_reference, how far the posterior
            moves in units of the reference uncertainty; |shift| < 0.5: robust
    width   sd_variant / sd_reference; above 1: less certain. Expected with fewer
            planets, on its own not a sign of sensitivity

alpha is the mass at 1 R_earth, an extrapolation for subsets without small
planets, so it moves opposite to gamma; the median mass at 2 R_earth (middle of
the sample) is reported as well.

4. Comparison with Wolfgang et al. (2016): M = 2.7 R^1.3, normal scatter 1.9 M_earth

Their scatter is normal in linear mass (the same 1.9 M_earth at every radius) and
2.7 R^1.3 is their mean mass; ours is log-normal (a fixed fraction of the mass)
and e^alpha R^gamma is the median. To compare like with like, our posterior is
converted to the mean and standard deviation of the log-normal:

    mean = m e^(sigma^2 / 2),   sd = m sqrt(e^(sigma^2) (e^(sigma^2) - 1)),   m = e^alpha R^gamma
"""

from __future__ import annotations

import arviz as az
import numpy as np
import pandas as pd

# ---------------------------------------------------------------- 1. convergence

RHAT_MAX = 1.01
ESS_MIN = 400
MAX_TREEDEPTH = 10   # PyMC's default limit for NUTS


#note for myself: -> at end of def. of function tells us what function returns, is not necessairy for code to run

def sampler_stats(idata: az.InferenceData) -> dict:
    #any warnings that could mean the sampler has problems;
    #divergences mean a trajectory is unstable (too curved, maybe small sigma), sampler might ignore this region -> leads to biased posterior
    #tree-depth: if hte sampler hits the limit, it is inefficient, but not wrong (trajectory is doubled until it turns around)
    #Bayesian fraction of missing information: if less than 0.3, sampler explores tails poorly
  
    stats = idata.sample_stats
    diverging = stats["diverging"].values                     # (chain, draw)
    depth = stats["tree_depth"].values
    return {
        "chains": int(diverging.shape[0]),
        "draws_per_chain": int(diverging.shape[1]),
        "divergences": int(diverging.sum()),
        "divergences_per_chain": diverging.sum(axis=1).astype(int).tolist(),
        "max_tree_depth": int(depth.max()),
        "draws_at_max_tree_depth": int((depth >= MAX_TREEDEPTH).sum()),
        "min_bfmi": float(np.min(az.bfmi(idata))),
    }


def worst_case(idata: az.InferenceData, var_names) -> pd.DataFrame:
    #Largest R-hat and smallest ESS per variable, e.g. over the 42 latent masses.
    table = az.summary(idata, var_names=list(var_names), kind="diagnostics", round_to="none")
    rows = []
    for name in var_names:
        sub = table[(table.index == name) | table.index.str.startswith(name + "[")]
        rows.append({
            "variable": name,
            "n": len(sub),
            "max_r_hat": sub["r_hat"].max(),
            "worst_element": sub["r_hat"].idxmax(),
            "min_ess_bulk": sub["ess_bulk"].min(),
            "min_ess_tail": sub["ess_tail"].min(),
        })
    return pd.DataFrame(rows).set_index("variable")


def check_convergence(idata: az.InferenceData, var_names,
                      rhat_max: float = RHAT_MAX, ess_min: float = ESS_MIN) -> dict[str, bool]:

    #each criterion we have at the top is checked, so a passed function means it converges
    table = az.summary(idata, var_names=list(var_names), kind="diagnostics", round_to="none")
    return {
        "no divergences": sampler_stats(idata)["divergences"] == 0,
        f"all r_hat < {rhat_max}": bool((table["r_hat"] < rhat_max).all()),
        f"all ess_bulk > {ess_min}": bool((table["ess_bulk"] > ess_min).all()),
        f"all ess_tail > {ess_min}": bool((table["ess_tail"] > ess_min).all()),
    }


def print_report(name: str, idata: az.InferenceData, params, latent=()) -> None:
    #prints a small report over the criterions, and whether it passed the convergence check
    #latent: bool on wether to call worst-case or not
    s = sampler_stats(idata)
    print(f"=== {name}: {s['chains']} chains x {s['draws_per_chain']} draws")
    print(f"divergences: {s['divergences']} (per chain {s['divergences_per_chain']})")
    print(f"max tree depth: {s['max_tree_depth']} (limit {MAX_TREEDEPTH}), "
          f"draws at the limit: {s['draws_at_max_tree_depth']}, min BFMI: {s['min_bfmi']:.2f}")
    cols = ["mean", "sd", "mcse_mean", "ess_bulk", "ess_tail", "r_hat"]
    print(az.summary(idata, var_names=list(params), round_to="none")[cols].round(4).to_string())
    if latent:
        print(worst_case(idata, latent).round(4).to_string())
    for criterion, ok in check_convergence(idata, list(params) + list(latent)).items():
        print(("OK    " if ok else "FAIL  ") + criterion)


# ---------------------------------------------------------------- 2. posterior predictive check

STATISTICS = ["mean mass", "sd of masses", "max mass", "negative masses", "chi2 around relation"]


def draws(group, name: str) -> np.ndarray:
    """Posterior draws of one variable with chains and draws merged: shape (draws, ...)."""
    #name is the name of the variable, stacks all chains into one array
    x = group[name].stack(s=("chain", "draw"))
    return x.transpose("s", *[d for d in x.dims if d != "s"]).values


def replicate_same_planets(idata: az.InferenceData, sample: pd.DataFrame, seed=None) -> np.ndarray:
    """(a) New measurements of the same planets: exp(ln_mass_latent) + m_err * noise.

    The same as pm.sample_posterior_predictive for mass_obs, for either model.
    Returns shape (draws, planets).
    """
    rng = np.random.default_rng(seed)
    m_true = np.exp(draws(idata.posterior, "ln_mass_latent"))
    m_err = sample["m_err"].to_numpy(dtype=float)
    return m_true + m_err * rng.standard_normal(m_true.shape)


def replicate_new_planets(idata: az.InferenceData, sample: pd.DataFrame, seed=None) -> np.ndarray:
    """(b) New planets with the same true radii, drawn from the population.

    Uses a new z for every planet and draw. A model without "sigma" in its
    posterior (the no-scatter model) gets sigma = 0. Returns shape (draws, planets).
    """
    #so check if model can replicate the data that is observed, the result here should look like the original masses
    rng = np.random.default_rng(seed) #rng: random noise generation
    post = idata.posterior
    alpha, gamma = draws(post, "alpha"), draws(post, "gamma")
    ln_r = draws(post, "ln_radius_latent")                       # true radii, not the measured ones
    sigma = draws(post, "sigma") if "sigma" in post else np.zeros_like(alpha)   # no sigma: without intrinsic scatter
    ln_m = alpha[:, None] + gamma[:, None] * ln_r + sigma[:, None] * rng.standard_normal(ln_r.shape)
    m_err = sample["m_err"].to_numpy(dtype=float)
    return np.exp(ln_m) + m_err * rng.standard_normal(ln_r.shape)   # add measurement error


def test_statistics(m, sample: pd.DataFrame, alpha, gamma) -> pd.DataFrame:
    """The test statistics of each data set (row of m), one row per parameter draw.

    m has shape (draws, planets); alpha and gamma have shape (draws,). chi2 uses
    the parameter draw of the same row.
    """
    #get statistics from all draws for all planets
    m = np.atleast_2d(m) #(nr of draws, 42) -> makes sure it even works for a single value without any shape problems
    alpha, gamma = np.atleast_1d(alpha), np.atleast_1d(gamma)
    r_obs = sample["r_obs"].to_numpy(dtype=float)
    m_err = sample["m_err"].to_numpy(dtype=float)
    #mass using model for every mass and draw, combined into the right shape -> for chi squared
    median_relation = np.exp(alpha[:, None] + gamma[:, None] * np.log(r_obs))   # (draws, planets)
    return pd.DataFrame({
        "mean mass": m.mean(axis=1),
        "sd of masses": m.std(axis=1, ddof=1),
        "max mass": m.max(axis=1),
        "negative masses": (m < 0).sum(axis=1),
        "chi2 around relation": (((m - median_relation) / m_err) ** 2).sum(axis=1),
    })


def p_values(m_rep: np.ndarray, sample: pd.DataFrame, alpha, gamma):
    """Test statistics of the replicated and the real data and the p-values P(T_rep >= T_obs).

    The real data are paired with every parameter draw, so that chi2 measures
    the real and the replicated data against the same relation.
    Returns (t_rep, t_obs, p) with p a Series indexed by statistic.
    """
    #compares reproduced and observed values, p (the test statistics of them)
    #m_rep comes from replicate_same_planets or replicate_new_planets
    m_obs = sample["m_obs"].to_numpy(dtype=float)   #the observed data
    t_rep = test_statistics(m_rep, sample, alpha, gamma)
    t_obs = test_statistics(np.broadcast_to(m_obs, m_rep.shape), sample, alpha, gamma)
    return t_rep, t_obs, (t_rep >= t_obs).mean()


def predictive_intervals(m_rep: np.ndarray, sample: pd.DataFrame, level: float = 0.9) -> pd.DataFrame:
    """Central predictive interval of each planet's observed mass and whether the real mass is inside.

    One row per planet. In-sample, about `level` of the planets should be inside
    (with 42 planets, give or take about 5 percentage points by chance).
    """
    #the real mass should be within 90% of the reproduced mass for about 90% of the planets
    tail = 100 * (1 - level) / 2
    lo, med, hi = np.percentile(m_rep, [tail, 50, 100 - tail], axis=0)
    m_obs = sample["m_obs"].to_numpy(dtype=float)
    return pd.DataFrame({
        "r_obs": sample["r_obs"].to_numpy(dtype=float),
        "m_obs": m_obs,
        "lower": lo,
        "median": med,
        "upper": hi,
        "inside": (m_obs >= lo) & (m_obs <= hi), #boolian array
    }, index=sample.index)


# ---------------------------------------------------------------- 3. sensitivity

# only the changed entries of models.PRIORS, one prior at a time
PRIOR_VARIANTS = {
    "alpha sd 0.5": {"alpha_sigma": 0.5},
    "alpha sd 2": {"alpha_sigma": 2.0},
    "alpha mean -0.5": {"alpha_mu": -0.5},
    "alpha mean 1.5": {"alpha_mu": 1.5},
    "gamma sd 0.4": {"gamma_sigma": 0.4},
    "gamma sd 1.5": {"gamma_sigma": 1.5},
    "gamma mean 1.0": {"gamma_mu": 1.0},
    "gamma mean 2.0": {"gamma_mu": 2.0},
    "sigma scale 0.25": {"sigma_scale": 0.25},   # sigma is the least constrained parameter: the one to watch
    "sigma scale 1.0": {"sigma_scale": 1.0},
    "ln R sd 1.0": {"ln_r_sigma": 1.0},          # almost flat over 1-4 R_earth
}

# in R_earth, inclusive like the data selection; the first one is the full sample.
# 1-2 / 2-4: small and large planets separately, split near the radius valley (~1.8 R_earth)
# but at 2 R_earth to keep enough planets in both halves (19 and 23)
RADIUS_RANGES = [(1.0, 4.0), (1.0, 3.0), (1.5, 4.0), (1.0, 2.0), (2.0, 4.0)]
SHIFT_MAX = 0.5


def radius_subset(sample: pd.DataFrame, lo: float, hi: float) -> pd.DataFrame:
    """The planets with lo <= r_obs <= hi, renumbered from 0 (the models use row positions)."""
    return sample[sample["r_obs"].between(lo, hi)].reset_index(drop=True)


def posterior_summary(idata: az.InferenceData, sample: pd.DataFrame, params, latent=(), seed=None) -> dict:
    """One row per fit: posterior of the population parameters, convergence and the chi2 p-value."""
    #one row per fit: posterior of the population parameters, convergence and the chi2 p-value
    row = {"planets": len(sample)}
    for p in params:
        x = draws(idata.posterior, p)
        row[f"{p} mean"], row[f"{p} sd"] = x.mean(), x.std()
        row[f"{p} 5%"], row[f"{p} 95%"] = np.percentile(x, [5, 95])   # 90% interval
    alpha, gamma = draws(idata.posterior, "alpha"), draws(idata.posterior, "gamma")
    #median mass at 2 R_earth, in the middle of the sample (alpha is the mass at 1 R_earth, an extrapolation for some subsets)
    m2 = np.exp(alpha + gamma * np.log(2.0))
    row["M(2 R_E)"], row["M(2 R_E) 5%"], row["M(2 R_E) 95%"] = np.percentile(m2, [50, 5, 95])
    worst = worst_case(idata, list(params) + list(latent))
    row["divergences"] = sampler_stats(idata)["divergences"]
    row["max r_hat"] = worst["max_r_hat"].max()
    row["min ess"] = min(worst["min_ess_bulk"].min(), worst["min_ess_tail"].min())
    m_rep = replicate_new_planets(idata, sample, seed=seed)
    row["chi2 p"] = p_values(m_rep, sample, alpha, gamma)[2]["chi2 around relation"]
    return row


def add_shifts(table: pd.DataFrame, reference: str, params) -> pd.DataFrame:
    """Shift and width of every row relative to the reference row (see the module docstring)."""
    #shift and width of every variant relative to the reference fit
    table = table.copy()
    ref = table.loc[reference]
    for p in params:
        table[f"{p} shift"] = (table[f"{p} mean"] - ref[f"{p} mean"]) / ref[f"{p} sd"]
        table[f"{p} width"] = table[f"{p} sd"] / ref[f"{p} sd"]
    return table


# ---------------------------------------------------------------- 4. comparison with Wolfgang et al. (2016)

WOLFGANG_2016 = {"C": 2.7, "gamma": 1.3, "scatter": 1.9}   # M = C R^gamma (mean), normal scatter in M_earth


def mass_moments(alpha, gamma, sigma, radii):
    """Median, mean and standard deviation (intrinsic scatter) of the true mass at the given radii.

    One row per posterior draw: shape (draws, radii). See the module docstring for the formulas.
    """
    #the mean and sd of the log-normal, to compare with Wolfgang et al., who use a normal scatter in linear mass
    alpha, gamma, sigma = (np.asarray(x, dtype=float)[:, None] for x in (alpha, gamma, sigma))
    median = np.exp(alpha + gamma * np.log(np.asarray(radii, dtype=float)))
    s2 = sigma ** 2
    return median, median * np.exp(s2 / 2), median * np.sqrt(np.exp(s2) * (np.exp(s2) - 1))


def single_planet_range(alpha, gamma, sigma, radii, level=0.9, seed=None, reps=10):
    """Central `level` range of the true mass of a single new planet at each radius (lower, upper).

    Like the light band of Theo's mass-radius figure: the typical relation plus scatter sigma * z,
    with ten z per posterior draw, each shared along the radius grid (smooth band edges).
    """
    rng = np.random.default_rng(seed)
    alpha, gamma, sigma = (np.asarray(x, dtype=float) for x in (alpha, gamma, sigma))
    ln_typical = alpha[:, None] + gamma[:, None] * np.log(np.asarray(radii, dtype=float))
    z = rng.standard_normal((len(alpha) * reps, 1))
    ln_single = np.repeat(ln_typical, reps, axis=0) + np.repeat(sigma, reps)[:, None] * z
    tail = 100 * (1 - level) / 2
    lower, upper = np.exp(np.percentile(ln_single, [tail, 100 - tail], axis=0))
    return lower, upper
