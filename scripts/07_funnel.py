"""Why the true masses are sampled non-centered: the funnel (Person 2).

Run from the repository root (a few seconds, no fit):

    python scripts/07_funnel.py

Illustrates the geometry the sampler sees for one planet's true mass, using draws from the
prior of the scatter, sigma ~ HalfNormal(0.5) as in models.build_model:

    centered      the sampler moves in (sigma, ln M - mu) with ln M - mu ~ N(0, sigma): at
                  small sigma the allowed range of ln M collapses (the neck of a funnel)
    non-centered  the sampler moves in (sigma, z) with z ~ N(0, 1) and ln M = mu + sigma * z:
                  the range of z does not depend on sigma

Both describe the same distribution of ln M. Writes results/figures/funnel.pdf.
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
import numpy as np  # noqa: E402

from exoplanets_bayesian import models  # noqa: E402
from exoplanets_bayesian.plotting import ORANGE  # noqa: E402

N_DRAWS = 3000
SEED = 2026


def main() -> int:
    rng = np.random.default_rng(SEED)
    sigma = np.abs(rng.normal(0, models.PRIORS["sigma_scale"], N_DRAWS))   # HalfNormal
    z = rng.standard_normal(N_DRAWS)

    fig, axes = plt.subplots(1, 2, figsize=(5, 2.1), sharey=True, constrained_layout=True)
    panels = [(sigma * z, r"$\ln M_i - \mu_i$", r"centered: sample $\ln M_i$"),
              (z, r"$z_i$", r"non-centered: sample $z_i$")]
    for ax, (x, xlabel, title) in zip(axes, panels):
        ax.scatter(x, sigma, s=4, color=ORANGE, alpha=0.35, lw=0, rasterized=True)
        ax.set_yscale("log")
        ax.set_xlim(-3.5, 3.5)
        ax.set_xlabel(xlabel)
        ax.set_title(title, fontsize=matplotlib.rcParams["legend.fontsize"] + 1)
        ax.spines[["top", "right"]].set_visible(False)
    axes[0].set_ylim(1e-3, 2)
    axes[0].set_ylabel(r"$\sigma$")

    out = ROOT / "results" / "figures" / "funnel.pdf"
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, metadata={"CreationDate": None}, dpi=300)
    print(f"wrote {out.relative_to(ROOT)}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
