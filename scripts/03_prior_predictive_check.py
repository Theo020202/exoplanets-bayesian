"""Prior predictive check of the mass-radius model (Person 2).

Run from the repository root:

    python scripts/03_prior_predictive_check.py

Draws parameters and 42 hypothetical planets from the priors of
models.build_model alone. Nothing measured enters the draws: the true radii come
from the radius prior, and the real sample only sets the number of planets, the
mass errors for the predicted observed masses and the points in the figure.
Prints what masses the priors imply and writes

    results/figures/prior_predictive_check.pdf      the typical mass exp(alpha) * R^gamma
        for 100 prior draws, with the measured planets for comparison
    results/figures/prior_predictive_measured.pdf   simulated measured masses (true masses
        from the prior plus the sample's measurement errors) against the real ones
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
import matplotlib.pyplot as plt  # noqa: E402
from matplotlib.lines import Line2D  # noqa: E402
import numpy as np  # noqa: E402
import pymc as pm  # noqa: E402

from exoplanets_bayesian import data, models  # noqa: E402
from exoplanets_bayesian.plotting import BLUE, INK, ORANGE  # noqa: E402

N_DRAWS = 1000
SEED = 2026
JUPITER_MASS = 317.8  # M_earth


def main() -> int:
    sample = data.load_sample()
    with models.build_model(sample):
        prior = pm.sample_prior_predictive(draws=N_DRAWS, random_seed=SEED).prior

    alpha = prior["alpha"].values.ravel()
    gamma = prior["gamma"].values.ravel()
    sigma = prior["sigma"].values.ravel()
    m_true = np.exp(prior["ln_mass_latent"].values.reshape(len(alpha), -1))
    rng = np.random.default_rng(SEED)
    m_obs_pred = m_true + sample["m_err"].to_numpy() * rng.standard_normal(m_true.shape)

    print(f"Prior predictive check, {N_DRAWS} draws, seed {SEED}")
    print("typical (median) mass exp(alpha) * R^gamma, 2.5% / 50% / 97.5% [M_earth]:")
    for r in (1, 2, 4):
        q = np.percentile(np.exp(alpha) * r**gamma, [2.5, 50, 97.5])
        print(f"  R = {r} R_earth: {q[0]:8.2f} {q[1]:8.2f} {q[2]:8.1f}")
    print(f"sigma, 2.5% / 50% / 97.5%: {np.round(np.percentile(sigma, [2.5, 50, 97.5]), 2)}")
    print(f"true masses of the 42 hypothetical planets above Jupiter: {np.mean(m_true > JUPITER_MASS):.1%}")
    q = np.percentile(m_obs_pred, [2.5, 50, 97.5])
    print(f"predicted observed masses (with the sample's mass errors), 2.5% / 50% / 97.5%: "
          f"{q[0]:.1f} / {q[1]:.1f} / {q[2]:.1f} M_earth, negative: {np.mean(m_obs_pred < 0):.1%}")

    save(plot_lines(sample, alpha, gamma), "prior_predictive_check.pdf")
    save(plot_measured(sample, m_obs_pred), "prior_predictive_measured.pdf")
    return 0


def save(fig, name):
    out = ROOT / "results" / "figures" / name
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, metadata={"CreationDate": None})
    plt.close(fig)
    print(f"wrote {out.relative_to(ROOT)}")


def plot_lines(sample, alpha, gamma):
    """The typical mass exp(alpha) * R^gamma for 100 prior draws, with the measured planets."""
    fig, ax = plt.subplots(figsize=(4.5, 3.3), constrained_layout=True)
    r_grid = np.geomspace(1, 4, 50)
    for a, g in zip(alpha[:100], gamma[:100]):
        ax.plot(r_grid, np.exp(a) * r_grid**g, color=ORANGE, alpha=0.25, lw=1)
    low = sample["m_obs"] < 0.1   # cannot be shown on the log axis
    points = ax.scatter(sample.loc[~low, "r_obs"], sample.loc[~low, "m_obs"], s=16, color=BLUE, zorder=3)
    below = ax.scatter(sample.loc[low, "r_obs"], np.full(low.sum(), 0.1), s=30, marker="v", color=BLUE,
                       zorder=3)
    ax.axhline(JUPITER_MASS, color=INK, ls="--", lw=0.8)
    ax.text(4, JUPITER_MASS * 1.15, "Jupiter", ha="right", va="bottom", color=INK,
            fontsize=matplotlib.rcParams["legend.fontsize"], zorder=6)   # above the legend box
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xticks([1, 1.5, 2, 3, 4], labels=["1", "1.5", "2", "3", "4"])
    ax.set_xticks([], minor=True)
    ax.set_xlabel(r"Radius [$R_\oplus$]")
    ax.set_ylabel(r"Mass [$M_\oplus$]")
    ax.grid(True, which="major", color="#e4e3df", lw=0.6, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)
    # the prior draws are drawn opaque in the legend. Opaque legend box, so the Jupiter line runs
    # behind it instead of through the entries.
    draws = Line2D([], [], color=ORANGE, lw=1)
    ax.legend([draws, points, below],
              [r"typical mass $e^{\alpha} R^{\gamma}$, 100 prior draws",
               "measured (for comparison only)",
               r"measured mass $< 0.1\,M_\oplus$, drawn at 0.1"],
              loc="upper left", frameon=True, framealpha=1, facecolor="white", edgecolor="none")
    return fig


def plot_measured(sample, m_obs_pred, lo=-15, hi=60, width=2.5):
    """Histogram of the simulated measured masses (all draws and planets), the real ones as ticks.

    Linear mass axis, because measured masses can be negative. Simulated values outside
    [lo, hi] count in the normalisation but are not drawn.
    """
    sim = m_obs_pred.ravel()
    shown = sim[(sim > lo) & (sim < hi)]
    small = matplotlib.rcParams["legend.fontsize"]
    fig, ax = plt.subplots(figsize=(4.5, 3.3), constrained_layout=True)
    ax.axvspan(lo, 0, color=INK, alpha=0.07, lw=0)
    ax.hist(shown, bins=np.arange(lo, hi + width / 2, width), weights=np.full(shown.size, 1 / (sim.size * width)),
            color=ORANGE, alpha=0.6, lw=0, label="simulated from the prior,\nwith the measurement errors")
    ymax = ax.get_ylim()[1]
    ax.plot(sample["m_obs"], np.full(len(sample), -0.06 * ymax), "|", ms=12, mew=1.5, color=BLUE,
            label=f"real measured masses ({len(sample)})")
    ax.set_ylim(-0.12 * ymax, 1.05 * ymax)
    ax.set_xlim(lo, hi)
    ax.text(lo + 1, 0.55 * ymax, f"{np.mean(sim < 0):.1%}\nbelow 0", color=INK,
            fontsize=small, va="center")
    ax.text(hi, 0.1 * ymax, f"{np.mean(sim > hi):.0%} above {hi}: not shown", ha="right", va="bottom",
            color=INK, fontsize=small)
    ax.set_xlabel(r"Measured mass [$M_\oplus$]")
    ax.set_yticks([])
    ax.spines[["top", "right", "left"]].set_visible(False)
    ax.legend(frameon=False, loc="upper right")
    return fig


if __name__ == "__main__":
    sys.exit(main())
