"""Prior predictive check of the mass-radius model (work package 2).

Run from the repository root:

    python scripts/03_prior_predictive_check.py

Draws parameters and 42 hypothetical planets from the priors of
models.build_model alone. Nothing measured enters the draws: the true radii come
from the radius prior, and the real sample only sets the number of planets, the
mass errors for the predicted observed masses and the points in the figure.
Prints what masses the priors imply and writes
results/figures/prior_predictive_check.pdf.
"""

from __future__ import annotations

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pymc as pm  # noqa: E402

from exoplanets_bayesian import data, models  # noqa: E402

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

    fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(10, 4), constrained_layout=True)
    r_grid = np.linspace(1, 4, 50)
    for a, g in zip(alpha[:100], gamma[:100]):
        ax1.plot(r_grid, np.exp(a) * r_grid**g, color="C1", alpha=0.15, lw=1)
    low = sample["m_obs"] < 0.1   # cannot be shown on the log axis
    ax1.scatter(sample.loc[~low, "r_obs"], sample.loc[~low, "m_obs"], s=12, color="C0", zorder=3,
                label="measured masses (not used)")
    ax1.scatter(sample.loc[low, "r_obs"], np.full(low.sum(), 0.1), s=20, marker="v", color="C3", zorder=3,
                label=r"measured mass $< 0.1\,M_\oplus$, drawn at 0.1")
    ax1.axhline(JUPITER_MASS, color="grey", ls="--", lw=0.8, label="Jupiter")
    ax1.set_yscale("log")
    ax1.set_xlabel(r"Radius [$R_\oplus$]")
    ax1.set_ylabel(r"Typical mass [$M_\oplus$]")
    ax1.set_title("100 relations drawn from the priors", fontsize=10)
    ax1.legend(fontsize=8, loc="upper left")
    ax2.hist(sigma, bins=40, color="C1", alpha=0.7)
    ax2.set_xlabel(r"Intrinsic scatter $\sigma$ (prior)")
    ax2.set_ylabel("Draws")

    out = ROOT / "results" / "figures" / "prior_predictive_check.pdf"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, metadata={"CreationDate": None})
    print(f"wrote {out.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
