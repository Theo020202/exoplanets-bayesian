"""Fitted mass-radius relation and posterior of the population parameters (Person 2).

Run from the repository root (about 1 minute):

    python scripts/06_mass_radius_relation.py

Fits the model with intrinsic scatter (models.fit_model) to all 42 planets with
the same sampler settings as scripts/04 and 05 (1000 tuning steps + 1000 draws,
4 chains, seed 2026), so the posterior is the one in
results/convergence_summary.csv. Prints the posterior of alpha, gamma and sigma
and the typical mass at 1, 2 and 4 R_earth, and writes

    results/figures/mass_radius_relation.pdf   the measurements with the posterior
        median relation exp(alpha) * R^gamma, its 90% band (uncertainty of the
        typical relation: alpha and gamma) and the 90% range of the true mass of a
        single new planet at that radius (adds the intrinsic scatter sigma)
    results/figures/prior_vs_posterior.pdf     prior and posterior of alpha, gamma, sigma
    results/figures/shrinkage.pdf              measured and inferred true mass of the planets
        measured below 0.1 M_earth and of the most precisely measured planet
    results/figures/scatter_log_vs_linear.pdf  the fitted scatter (a factor exp(sigma)) next
        to a scatter of constant Earth masses with the same width at 2 R_earth
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
# text sizes chosen so the figure stays legible when projected on a slide
matplotlib.rcParams.update({"font.size": 11, "legend.fontsize": 9.5})
import arviz as az  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.legend_handler import HandlerTuple  # noqa: E402
import numpy as np  # noqa: E402
from scipy import stats  # noqa: E402

from exoplanets_bayesian import data, models  # noqa: E402
from exoplanets_bayesian.plotting import BLUE, INK, ORANGE  # noqa: E402

SEED = 2026
LEVEL = 0.90                      # same level as the intervals in the cross-validation and model checks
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

    fig, ax = plt.subplots(figsize=(4.5, 3.3), constrained_layout=True)
    single = ax.fill_between(r_grid, one_lo, one_hi, color=ORANGE, alpha=0.15, lw=0)
    typical = ax.fill_between(r_grid, typ_lo, typ_hi, color=ORANGE, alpha=0.4, lw=0)
    (median,) = ax.plot(r_grid, typ_med, color=ORANGE, lw=2)

    low = sample["m_obs"] < FLOOR
    ok = sample[~low]
    measured = ax.errorbar(ok["r_obs"], ok["m_obs"], xerr=ok["r_err"], yerr=ok["m_err"], fmt="o", ms=4,
                           color=BLUE, ecolor=BLUE, elinewidth=0.8, alpha=0.85, zorder=3)
    below = ax.scatter(sample.loc[low, "r_obs"], np.full(low.sum(), FLOOR), marker="v", s=30,
                       color=BLUE, zorder=3)

    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([1, 1.5, 2, 3, 4], labels=["1", "1.5", "2", "3", "4"])
    ax.set_xticks([], minor=True)
    ax.set_ylim(FLOOR * 0.8, 400)     # room above the data for the legend
    ax.set_xlabel(r"Radius [$R_\oplus$]")
    ax.set_ylabel(r"Mass [$M_\oplus$]")
    ax.grid(True, which="major", color="#e4e3df", lw=0.6, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)
    # three entries: the median line and its band share one (both describe the typical relation),
    # and so do the measured points and triangles (both are measurements; symbols side by side)
    both_measured = (measured, below)
    ax.legend([(typical, median), single, both_measured],
              [f"typical mass $e^{{\\alpha}} R^{{\\gamma}}$: median, {LEVEL:.0%} band",
               f"scatter $\\sigma$ around the typical mass: {LEVEL:.0%} band",
               f"measured; triangles: $< {FLOOR}\\,M_\\oplus$, drawn at {FLOOR}"],
              handler_map={both_measured: HandlerTuple(ndivide=None, pad=0.4)},
              frameon=False, loc="upper left")
    return fig


def plot_shrinkage(sample, alpha, gamma, ln_mass, n_precise=1):
    """Measured mass and inferred true mass of the noisiest and the most precise planets.

    One row per planet: the measurement (mean +- 1 error), the posterior median and LEVEL
    interval of its true mass, and the typical mass exp(alpha) * R^gamma at its measured radius.
    Rows: the planets measured below FLOOR (the triangles of the relation figure), then the
    n_precise planets with the smallest relative mass error, for contrast.
    """
    rel = sample["m_err"] / sample["m_obs"].abs()
    noisy = list(sample.index[sample["m_obs"] < FLOOR])
    precise = list(rel.drop(noisy).nsmallest(n_precise).index)
    rows = noisy + precise
    q = [100 * (1 - LEVEL) / 2, 50, 100 * (1 + LEVEL) / 2]

    fig, ax = plt.subplots(figsize=(4.5, 3.3), constrained_layout=True)
    for y, i in enumerate(reversed(rows)):
        pos = sample.index.get_loc(i)
        m, e, r = sample.loc[i, ["m_obs", "m_err", "r_obs"]]
        lo, med, hi = np.percentile(np.exp(ln_mass[:, pos]), q)
        typical = np.median(np.exp(alpha + gamma * np.log(r)))
        measured = ax.errorbar(m, y + 0.15, xerr=e, fmt="o", ms=5, color=BLUE, elinewidth=1.5, capsize=0)
        inferred = ax.errorbar(med, y - 0.15, xerr=[[med - lo], [hi - med]], fmt="o", ms=5, color=ORANGE,
                               elinewidth=1.5, capsize=0)
        (tick,) = ax.plot(typical, y, "|", ms=14, mew=2, color=INK)
        print(f"  planet {pos}: R_obs {r:.2f}, M_obs {m:.2f} +- {e:.2f} -> true mass {med:.2f} "
              f"({lo:.2f} - {hi:.2f}), typical {typical:.2f}")
    ax.set_yticks(range(len(rows)),
                  labels=[f"{sample.loc[i, 'r_obs']:.2f} $R_\\oplus$" for i in reversed(rows)])
    ax.axhline(len(precise) - 0.5, color="#e4e3df", lw=0.8)
    ax.axvline(0, color=INK, lw=0.6, ls=":")
    ax.set_xlabel(r"Mass [$M_\oplus$]")
    ax.set_ylim(-0.6, len(rows) - 0.4 + 1.3)     # room on top for the legend
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.tick_params(axis="y", length=0)
    left = ax.get_xlim()[0]
    small = matplotlib.rcParams["legend.fontsize"]
    ax.text(left, len(precise) - 0.4, "large errors", va="bottom", color=INK, fontsize=small)
    ax.text(left, len(precise) - 0.6, "small error", va="top", color=INK, fontsize=small)
    ax.legend([measured, inferred, tick],
              ["measured $\\pm$ error", f"inferred true mass: median, {LEVEL:.0%}", "typical mass at its radius"],
              frameon=False, loc="upper left")
    return fig


def plot_scatter_log_vs_linear(alpha, gamma, sigma, r_match=2.0):
    """+-1 sigma scatter around the median relation: a factor exp(sigma) vs constant Earth masses.

    Posterior medians of alpha, gamma, sigma. The constant scatter s (in M_earth) is chosen so
    that both bands have the same upper edge at r_match; it is an illustration, not a fit.
    """
    a, g, s = np.median(alpha), np.median(gamma), np.median(sigma)
    r_grid = np.geomspace(1, 4, 100)
    typical = np.exp(a) * r_grid**g
    s_lin = np.exp(a) * r_match**g * (np.exp(s) - 1)
    fig, axes = plt.subplots(1, 2, figsize=(5, 2.1), sharey=True, constrained_layout=True)
    bands = [(typical / np.exp(s), typical * np.exp(s), "ours: factor $e^{\\pm\\sigma}$"),
             (np.clip(typical - s_lin, 1e-3, None), typical + s_lin, f"constant: $\\pm {s_lin:.1f}\\,M_\\oplus$")]
    for ax, (lo, hi, title) in zip(axes, bands):
        ax.fill_between(r_grid, lo, hi, color=ORANGE, alpha=0.35, lw=0)
        ax.plot(r_grid, typical, color=ORANGE, lw=2)
        ax.set_title(title, fontsize=matplotlib.rcParams["legend.fontsize"] + 1)
        ax.set_xscale("log")
        ax.set_yscale("log")
        ax.set_xticks([1, 1.5, 2, 3, 4], labels=["1", "1.5", "2", "3", "4"])
        ax.set_xticks([], minor=True)
        ax.set_xlabel(r"Radius [$R_\oplus$]")
        ax.grid(True, which="major", color="#e4e3df", lw=0.6, zorder=0)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylim(0.3, 60)
    axes[0].set_yticks([0.3, 1, 3, 10, 30], labels=["0.3", "1", "3", "10", "30"])
    axes[0].set_yticks([], minor=True)
    axes[0].set_ylabel(r"Mass [$M_\oplus$]")
    print(f"constant scatter with the same upper edge at {r_match} R_earth: {s_lin:.2f} M_earth; "
          f"lower edge reaches 0 below R = {(s_lin / np.exp(a)) ** (1 / g):.2f} R_earth")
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
    fig, axes = plt.subplots(1, 3, figsize=(7, 2.3), constrained_layout=True)
    for ax, name in zip(axes, ["alpha", "gamma", "sigma"]):
        x = np.linspace(*ranges[name], 400)
        ax.hist(posterior[name], bins=50, density=True, color=ORANGE, alpha=0.6, label="posterior")
        ax.plot(x, priors[name].pdf(x), color=INK, lw=1.5, ls="--", label="prior")
        ax.set_xlim(ranges[name])
        ax.set_xlabel(LABELS[name])
        ax.set_yticks([])
        ax.spines[["top", "right", "left"]].set_visible(False)
    axes[0].legend(frameon=False, loc="upper left")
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
    print(f"shrinkage: measured mass and inferred true mass (median, {LEVEL:.0%}) [M_earth]:")
    ln_mass = idata.posterior["ln_mass_latent"].values.reshape(-1, len(sample))
    save(plot_shrinkage(sample, post["alpha"], post["gamma"], ln_mass), "shrinkage.pdf")
    save(plot_scatter_log_vs_linear(post["alpha"], post["gamma"], post["sigma"]), "scatter_log_vs_linear.pdf")
    return 0


if __name__ == "__main__":
    sys.exit(main())
