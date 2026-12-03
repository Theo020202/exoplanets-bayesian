"""Fitted mass-radius relation and posterior of the population parameters (Person 2).

Run from the repository root (about 1 minute):

    python scripts/06_mass_radius_relation.py

Fits the model with intrinsic scatter (models.fit_model) to all 42 planets with
the same sampler settings as scripts/04 and 05 (1000 tuning steps + 1000 draws,
4 chains, seed 2026), so the posterior is the one in
results/convergence_summary.csv. Prints the posterior of alpha, gamma and sigma
and the typical mass at 1, 2 and 4 R_earth, and writes

    results/figures/mass_radius_relation.pdf   the measurements with the posterior
        median relation exp(alpha) * R^gamma, its 94% band (uncertainty of the
        typical relation: alpha and gamma) and the 94% range of the true mass of a
        single new planet at that radius (adds the intrinsic scatter sigma)
    results/figures/prior_vs_posterior.pdf     prior and posterior of alpha, gamma, sigma
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import arviz as az  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

from exoplanets_bayesian import data, models  # noqa: E402
from exoplanets_bayesian.plotting import BLUE, INK, ORANGE  # noqa: E402

SEED = 2026
LEVEL = 0.94                      # same credibility level as the HDIs in the summary tables
FLOOR = 0.1                       # M_earth: measured masses below this are drawn here (log axis)
LABELS = {"alpha": r"$\alpha$", "gamma": r"$\gamma$", "sigma": r"$\sigma$"}


def save(fig, name):
    out = ROOT / "results" / "figures" / name
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, metadata={"CreationDate": None})
    plt.close(fig)
    print(f"wrote {out.relative_to(ROOT)}")


def plot_relation(sample, alpha, gamma, sigma, rng):
    """Measurements, median relation, its band, and the range for a single planet (log-log axes)."""
    r_grid = np.geomspace(1, 4, 100)
    ln_typical = alpha[:, None] + gamma[:, None] * np.log(r_grid)          # (draws, grid)
    # a new planet: the typical relation plus scatter sigma * z. Ten z per posterior draw, each
    # z shared along the radius grid, so the band edges are smooth curves, not Monte Carlo noise.
    reps = 10
    z = rng.standard_normal((len(alpha) * reps, 1))
    ln_single = np.repeat(ln_typical, reps, axis=0) + np.repeat(sigma, reps)[:, None] * z
    q = [100 * (1 - LEVEL) / 2, 50, 100 * (1 + LEVEL) / 2]
    typ_lo, typ_med, typ_hi = np.exp(np.percentile(ln_typical, q, axis=0))
    one_lo, _, one_hi = np.exp(np.percentile(ln_single, q, axis=0))

    fig, ax = plt.subplots(figsize=(7, 4.8), constrained_layout=True)
    ax.fill_between(r_grid, one_lo, one_hi, color=ORANGE, alpha=0.15, lw=0,
                    label=f"{LEVEL:.0%} range for a single planet (with scatter $\\sigma$)")
    ax.fill_between(r_grid, typ_lo, typ_hi, color=ORANGE, alpha=0.4, lw=0,
                    label=f"{LEVEL:.0%} band of the typical relation ($\\alpha$, $\\gamma$)")
    ax.plot(r_grid, typ_med, color=ORANGE, lw=2,
            label=r"posterior median $e^{\alpha} R^{\gamma}$")

    low = sample["m_obs"] < FLOOR
    ok = sample[~low]
    ax.errorbar(ok["r_obs"], ok["m_obs"], xerr=ok["r_err"], yerr=ok["m_err"], fmt="o", ms=4,
                color=BLUE, ecolor=BLUE, elinewidth=0.8, alpha=0.85, zorder=3, label="measured ±1σ")
    ax.scatter(sample.loc[low, "r_obs"], np.full(low.sum(), FLOOR), marker="v", s=30, color=BLUE,
               zorder=3, label=f"measured mass $< {FLOOR}\\,M_\\oplus$, drawn at {FLOOR}")

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([1, 1.5, 2, 3, 4], labels=["1", "1.5", "2", "3", "4"])
    ax.set_xticks([], minor=True)
    ax.set_ylim(FLOOR * 0.8, 100)
    ax.set_xlabel(r"Radius [$R_\oplus$]")
    ax.set_ylabel(r"Mass [$M_\oplus$]")
    ax.set_title("Inferred mass–radius relation (42 planets)", fontsize=11)
    ax.grid(True, which="major", color="#e4e3df", lw=0.6, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=8, loc="upper left")
    return fig


def plot_prior_vs_posterior(posterior):
    """Prior density (line) and posterior histogram of alpha, gamma, sigma."""
    p = models.PRIORS
    priors = {
        "alpha": stats.norm(p["alpha_mu"], p["alpha_sigma"]),
        "gamma": stats.norm(p["gamma_mu"], p["gamma_sigma"]),
        "sigma": stats.halfnorm(scale=p["sigma_scale"]),
    }
    ranges = {"alpha": (-2, 3), "gamma": (-0.5, 3.5), "sigma": (0, 1.5)}
    fig, axes = plt.subplots(1, 3, figsize=(10, 3), constrained_layout=True)
    for ax, name in zip(axes, ["alpha", "gamma", "sigma"]):
        x = np.linspace(*ranges[name], 400)
        ax.hist(posterior[name], bins=50, density=True, color=ORANGE, alpha=0.6, label="posterior")
        ax.plot(x, priors[name].pdf(x), color=INK, lw=1.5, ls="--", label="prior")
        ax.set_xlim(ranges[name])
        ax.set_xlabel(LABELS[name], fontsize=12)
        ax.set_yticks([])
        ax.spines[["top", "right", "left"]].set_visible(False)
    axes[0].legend(frameon=False, fontsize=9)
    fig.suptitle("Prior and posterior of the population parameters", fontsize=11)
    return fig


def main() -> int:
    sample = data.load_sample()
    idata = models.fit_model(sample, draws=1000, tune=1000, chains=4, random_seed=SEED, progressbar=False)

    n_div = int(idata.sample_stats["diverging"].sum())
    print(f"divergences: {n_div}" + ("  (see results/convergence_sampler.csv)" if n_div else ""))
    print(az.summary(idata, var_names=["alpha", "gamma", "sigma"], hdi_prob=LEVEL).round(3))

    post = {name: idata.posterior[name].values.ravel() for name in ("alpha", "gamma", "sigma")}
    print(f"typical (median) mass exp(alpha) * R^gamma, posterior median and {LEVEL:.0%} interval [M_earth]:")
    for r in (1, 2, 4):
        m = np.exp(post["alpha"] + post["gamma"] * np.log(r))
        lo, med, hi = np.percentile(m, [100 * (1 - LEVEL) / 2, 50, 100 * (1 + LEVEL) / 2])
        print(f"  R = {r} R_earth: {med:5.1f}  ({lo:.1f} - {hi:.1f})")
    print(f"scatter factor exp(sigma), posterior median: {np.exp(np.median(post['sigma'])):.2f}")

    rng = np.random.default_rng(SEED)
    save(plot_relation(sample, post["alpha"], post["gamma"], post["sigma"], rng), "mass_radius_relation.pdf")
    save(plot_prior_vs_posterior(post), "prior_vs_posterior.pdf")
    return 0


if __name__ == "__main__":
    sys.exit(main())
