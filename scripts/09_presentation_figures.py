"""Slide and backup figures of Mariasole's presentation part (no fitting, no sampling).

Run from the repository root (a few seconds):

    python scripts/09_presentation_figures.py                       # all six figures
    python scripts/09_presentation_figures.py --only final          # final recovery figures (slide 5, M4, M5)
    python scripts/09_presentation_figures.py --only talk           # slide 1 and slide 4 figures
    python scripts/09_presentation_figures.py --only final --out-dir /tmp/check   # write elsewhere

Current slide figures ("talk": drawn at their size on a 16 cm x 9 cm slide, 9-10 pt text, no notes;
the slide text explains them). Inputs are saved files only:

    talk:  data/processed/planet_sample.csv (script 01) and the stored seed-42 reference dataset
           in data/simulated/ (script 02; hashes checked against its configuration)
           -> results/figures/mass_radius_observed_talk.pdf          slide 1
              results/figures/synthetic_truth_talk.pdf               slide 4, left
              results/figures/synthetic_observations_talk.pdf        slide 4, right
    final: results/recovery_final/summary_acceptable.csv, summary_completed.csv
           (the final recovery campaign, scripts/10; no traces needed)
           -> results/figures/recovery_campaign_300_errors_talk.pdf     slide 5
              results/figures/recovery_campaign_300_inclusion_talk.pdf  backup M4
              results/figures/recovery_campaign_300_widths_talk.pdf     backup M5

Only saved files are read: no fitting, no sampling, no MCMC traces.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
# as in scripts/03-07: large text, so it stays legible when projected
matplotlib.rcParams.update({"font.size": 11, "legend.fontsize": 9.5, "axes.titlesize": 11})
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from exoplanets_bayesian import data, plotting, simulation, validation  # noqa: E402

FIGURES = ROOT / "results" / "figures"
FINAL = ROOT / "results" / "recovery_final"


def save(fig, name: str) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / name, metadata={"CreationDate": None})
    plt.close(fig)
    shown = FIGURES.relative_to(ROOT) if FIGURES.is_relative_to(ROOT) else FIGURES
    print(f"wrote {shown}/{name}")


def talk_figures() -> None:
    """Slide 1 and slide 4 figures, from the observed sample and the stored reference dataset."""
    with matplotlib.rc_context(plotting.TALK_RC):
        sample = data.load_sample()
        if len(sample) != 42:
            raise ValueError(f"expected the 42 selected planets, got {len(sample)}")
        fig, ax = plt.subplots(figsize=(3.3, 2.2), constrained_layout=True)
        plotting.plot_mass_radius(sample, ax=ax, title=None)
        ax.legend(frameon=False, loc="lower right", handlelength=1.2)  # empty corner; talk font size
        save(fig, "mass_radius_observed_talk.pdf")

        cfg = simulation.load_synthetic_config()
        for f, digest in cfg["output_sha256"].items():
            if data.sha256_of(simulation.SIM_DIR / f) != digest:
                raise ValueError(f"{f} does not match the SHA-256 in the synthetic configuration")
        obs, truth = simulation.load_synthetic_observations(), simulation.load_synthetic_truth()
        bounds = (cfg["true_radius_distribution"]["r_min"], cfg["true_radius_distribution"]["r_max"])
        for panel in ("truth", "observations"):
            save(plotting.plot_synthetic_panel(obs, truth, cfg["parameters"], bounds, panel),
                 f"synthetic_{panel}_talk.pdf")


def final_figures() -> None:
    """Final recovery campaign (scripts/10, results/recovery_final/), from its saved summaries only."""
    paths = [FINAL / "summary_acceptable.csv", FINAL / "summary_completed.csv"]
    missing = [p for p in paths if not p.exists()]
    if missing:
        raise SystemExit(f"missing {', '.join(str(p.relative_to(ROOT)) for p in missing)}; "
                         "run python scripts/10_recovery_campaign.py first")
    acceptable, completed = (pd.read_csv(p) for p in paths)
    with matplotlib.rc_context(plotting.TALK_RC):
        save(plotting.plot_campaign300_errors_talk(acceptable), "recovery_campaign_300_errors_talk.pdf")
        save(plotting.plot_campaign300_inclusion_talk(acceptable, completed, validation.RECOVERY_LEVEL),
             "recovery_campaign_300_inclusion_talk.pdf")
        save(plotting.plot_campaign300_widths_talk(acceptable, completed), "recovery_campaign_300_widths_talk.pdf")


FIGURES_BY_GROUP = {"talk": talk_figures, "final": final_figures}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--only", choices=sorted(FIGURES_BY_GROUP), help="make one group of figures only")
    ap.add_argument("--out-dir", type=Path, default=None, help="write the figures here instead of results/figures/")
    args = ap.parse_args()
    if args.out_dir is not None:
        global FIGURES
        FIGURES = args.out_dir.resolve()
    for name, make in FIGURES_BY_GROUP.items():
        if args.only in (None, name):
            make()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
