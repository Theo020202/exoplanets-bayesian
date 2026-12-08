"""Slide and backup figures of Mariasole's presentation part (no fitting, no sampling).

Run from the repository root (a few seconds):

    python scripts/09_presentation_figures.py                 # all figures
    python scripts/09_presentation_figures.py --only campaign # campaign figures only (no traces needed)

Slide-ready like the team's scripts 03-07: small figures with large text, team colours,
no figure titles (the slide title says what a figure shows). Reads only saved inputs:

    data/processed/planet_sample.csv        the 42 selected planets (script 01)
    data/simulated/                         reference observations, truth, configuration
                                            (script 02); hashes checked against the configuration
    results/traces/recovery_initial.nc      saved posterior of the initial recovery trial and
    results/recovery_initial_summary.csv    its summary (both from script 08; the trace is
                                            ignored by Git: recreate it with
                                            python scripts/08_parameter_recovery.py)
    results/recovery_campaign/summary_acceptable.csv, summary_completed.csv
                                            the repeated campaign's summaries (script 10);
                                            the campaign traces are not needed

Writes
    results/figures/mass_radius_observed_slide.pdf        observed mass vs radius, all 42 planets
    results/figures/synthetic_reference_data.pdf          truth and noisy observations of the
                                                          synthetic reference dataset
    results/figures/recovery_initial_posteriors_slide.pdf posteriors of alpha, gamma, sigma with
                                                          true values and 90% credible intervals
    results/figures/recovery_campaign_errors.pdf          mean error of the posterior mean per
                                                          uncertainty scenario (acceptable fits)
    results/figures/recovery_campaign_inclusion.pdf       share of 90% credible intervals containing
                                                          the truth, Wilson intervals (backup)
    results/figures/recovery_campaign_widths.pdf          mean 90% credible-interval width (backup)

The original results/figures/mass_radius_observed.pdf (script 01) and
recovery_initial_posteriors.pdf (script 08) are left unchanged.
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
import arviz as az  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import pandas as pd  # noqa: E402

from exoplanets_bayesian import data, plotting, simulation, validation  # noqa: E402

FIGURES = ROOT / "results" / "figures"
TRACE = ROOT / "results" / "traces" / "recovery_initial.nc"
SUMMARY = ROOT / "results" / "recovery_initial_summary.csv"
CAMPAIGN = ROOT / "results" / "recovery_campaign"


def save(fig, name: str) -> None:
    FIGURES.mkdir(parents=True, exist_ok=True)
    fig.savefig(FIGURES / name, metadata={"CreationDate": None})
    plt.close(fig)
    print(f"wrote results/figures/{name}")


def observed_figure() -> None:
    sample = data.load_sample()
    if len(sample) != 42:
        raise ValueError(f"expected the 42 selected planets, got {len(sample)}")
    fig, ax = plt.subplots(figsize=(4.5, 3.3), constrained_layout=True)
    plotting.plot_mass_radius(sample, ax=ax, title=None)
    save(fig, "mass_radius_observed_slide.pdf")


def synthetic_figure() -> None:
    cfg = simulation.load_synthetic_config()
    for f, digest in cfg["output_sha256"].items():
        if data.sha256_of(simulation.SIM_DIR / f) != digest:
            raise ValueError(f"{f} does not match the SHA-256 in the synthetic configuration")
    obs = simulation.load_synthetic_observations()
    truth = simulation.load_synthetic_truth()
    bounds = (cfg["true_radius_distribution"]["r_min"], cfg["true_radius_distribution"]["r_max"])
    save(plotting.plot_synthetic_reference(obs, truth, cfg["parameters"], bounds), "synthetic_reference_data.pdf")


def recovery_figure() -> None:
    if not TRACE.exists() or not SUMMARY.exists():
        raise SystemExit(f"missing {TRACE.relative_to(ROOT)} or {SUMMARY.relative_to(ROOT)}; "
                         "recreate them with: python scripts/08_parameter_recovery.py")
    idata = az.from_netcdf(TRACE)
    summary = pd.read_csv(SUMMARY)  # the saved numbers: the shaded intervals match the table exactly
    fig = plotting.plot_recovery_posteriors(idata, summary, validation.RECOVERY_LEVEL, figsize=(7.0, 2.5),
                                            label="Synthetic data — initial recovery experiment")
    save(fig, "recovery_initial_posteriors_slide.pdf")


def campaign_figures() -> None:
    """From the saved summary tables of scripts/10 only: no traces, no inference."""
    paths = [CAMPAIGN / "summary_acceptable.csv", CAMPAIGN / "summary_completed.csv"]
    missing = [p for p in paths if not p.exists()]
    if missing:
        raise SystemExit(f"missing {', '.join(str(p.relative_to(ROOT)) for p in missing)}; "
                         "run python scripts/10_recovery_campaign.py first")
    acceptable, completed = (pd.read_csv(p) for p in paths)
    save(plotting.plot_campaign_errors(acceptable), "recovery_campaign_errors.pdf")
    save(plotting.plot_campaign_inclusion(acceptable, completed, validation.RECOVERY_LEVEL),
         "recovery_campaign_inclusion.pdf")
    save(plotting.plot_campaign_widths(acceptable, completed, validation.RECOVERY_LEVEL),
         "recovery_campaign_widths.pdf")


FIGURES_BY_GROUP = {"observed": observed_figure, "synthetic": synthetic_figure,
                    "initial": recovery_figure, "campaign": campaign_figures}


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--only", choices=sorted(FIGURES_BY_GROUP), help="make one group of figures only")
    args = ap.parse_args()
    for name, make in FIGURES_BY_GROUP.items():
        if args.only in (None, name):
            make()
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
