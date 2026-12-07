"""Initial parameter-recovery trial: fit the shared model to the synthetic reference dataset.

Run from the repository root (about 1 minute):

    python scripts/08_parameter_recovery.py

The stored reference dataset (data/simulated/, 42 planets, data seed 42) is fitted
with the shared model with intrinsic scatter (models.fit_model, priors unchanged)
and the posteriors of alpha, gamma and sigma are compared with the generating values.

Observations, truth and configuration are loaded separately. Only m_obs, m_err,
r_obs and r_err reach the model; the true parameters (from the configuration) and
the true masses and radii (from the truth file) are used only after the fit.

Sampler settings are the team's (scripts/04 and 05): 4 chains x 1000 draws after
1000 tuning steps, target_accept = models.TARGET_ACCEPT (0.95). MCMC seed 2042, as
fixed in advance in the recovery plan (data/README.md). Convergence criteria are the
team's (diagnostics.py): no divergences, R-hat < 1.01, bulk and tail ESS > 400, for
the population parameters and all latent per-planet variables.

A single fit checks integration, sampling and run time; it does not establish
recovery. Repeated recovery and coverage need the planned campaign.

Writes
    results/traces/recovery_initial.nc         posterior trace (not committed)
    results/recovery_initial_summary.csv       one row per parameter: truth, posterior
                                               summary, 90% interval, diagnostics
    results/recovery_initial_run.json          run record: hashes, model version,
                                               seeds, settings, diagnostics, run time
    results/figures/recovery_initial_posteriors.pdf
"""

from __future__ import annotations

import argparse
import json
import platform
import subprocess
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
matplotlib.rcParams.update({"font.size": 11, "legend.fontsize": 9.5, "axes.titlesize": 11})  # as scripts/05
import arviz as az  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pymc as pm  # noqa: E402

from exoplanets_bayesian import data, diagnostics, models, simulation, validation  # noqa: E402
from exoplanets_bayesian.plotting import plot_recovery_posteriors  # noqa: E402

RESULTS = ROOT / "results"
NAME = "recovery_initial"
LATENT = ["ln_radius_latent", "z", "ln_mass_latent"]
MCMC_SEED = 2042  # recovery plan, "Initial trial"


def git(*args) -> str:
    try:
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unavailable"


def load_reference(sim_dir: Path):
    """Observations, truth and configuration, read separately; stored files checked against their hashes."""
    cfg = simulation.load_synthetic_config(sim_dir / simulation.CONFIG_FILE)
    for f, digest in cfg["output_sha256"].items():
        if data.sha256_of(sim_dir / f) != digest:
            raise ValueError(f"{f} does not match the SHA-256 in {simulation.CONFIG_FILE}")
    obs = simulation.load_synthetic_observations(sim_dir / simulation.OBS_FILE)
    truth = simulation.load_synthetic_truth(sim_dir / simulation.TRUTH_FILE)
    return obs, truth, cfg


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--draws", type=int, default=1000)
    ap.add_argument("--tune", type=int, default=1000)
    ap.add_argument("--chains", type=int, default=4)
    ap.add_argument("--seed", type=int, default=MCMC_SEED, help="MCMC seed")
    ap.add_argument("--sim-dir", type=Path, default=simulation.SIM_DIR)
    ap.add_argument("--results-dir", type=Path, default=RESULTS)
    args = ap.parse_args()

    obs, truth, cfg = load_reference(args.sim_dir)
    sample = validation.model_input(obs)  # measurements and uncertainties only
    settings = dict(draws=args.draws, tune=args.tune, chains=args.chains, random_seed=args.seed,
                    target_accept=models.TARGET_ACCEPT)

    start = time.perf_counter()
    idata = models.fit_model(sample, progressbar=False, **settings)
    runtime = time.perf_counter() - start

    # ---- after the fit: truth enters only from here on
    true_params = cfg["parameters"]
    summary = validation.recovery_summary(idata, true_params)
    resid = np.log(truth["m_true"]) - true_params["alpha"] - true_params["gamma"] * np.log(truth["r_true"])
    realised_sigma = float(resid.std(ddof=1))  # scatter actually drawn in this dataset (0.22, see README)
    # Least-squares line through the true (ln R, ln M) of this dataset: the relation this
    # particular draw contains. With 42 planets it differs from the generating values by chance,
    # and a posterior is expected to follow the draw, not the generating values.
    gamma_ls, alpha_ls = np.polyfit(np.log(truth["r_true"]), np.log(truth["m_true"]), 1)
    realised_ls = {"alpha": round(float(alpha_ls), 4), "gamma": round(float(gamma_ls), 4)}

    stats = diagnostics.sampler_stats(idata)
    everything = list(validation.RECOVERY_PARAMS) + LATENT
    worst = diagnostics.worst_case(idata, everything)
    checks = diagnostics.check_convergence(idata, everything)

    out = args.results_dir
    (out / "traces").mkdir(parents=True, exist_ok=True)
    (out / "figures").mkdir(parents=True, exist_ok=True)
    trace_path = out / "traces" / f"{NAME}.nc"
    idata.to_netcdf(trace_path)
    summary.round(4).to_csv(out / f"{NAME}_summary.csv", index=False, lineterminator="\n")
    fig = plot_recovery_posteriors(idata, summary, validation.RECOVERY_LEVEL)
    fig.savefig(out / "figures" / f"{NAME}_posteriors.pdf", metadata={"CreationDate": None})
    plt.close(fig)

    model_file = "src/exoplanets_bayesian/models.py"
    record = {
        "experiment": "initial parameter-recovery trial (single fit, not a coverage study)",
        "data": {
            "directory": str(args.sim_dir.resolve().relative_to(ROOT)) if args.sim_dir.resolve().is_relative_to(ROOT) else str(args.sim_dir),
            "sha256": {f: data.sha256_of(args.sim_dir / f) for f in
                       (simulation.OBS_FILE, simulation.TRUTH_FILE, simulation.CONFIG_FILE)},
            "uncertainty_source_sha256": cfg["measurement_uncertainties"]["source_sha256"],
            "n_planets": len(sample),
            "data_seed": cfg["seed"],
            "true_parameters": true_params,
            "realised_sigma": round(realised_sigma, 4),
            "realised_least_squares": realised_ls,
            "true_radius_distribution": cfg["true_radius_distribution"],
        },
        "model": {
            "function": "models.fit_model (model with intrinsic scatter)",
            "priors": models.PRIORS,
            "git_commit": git("rev-parse", "HEAD"),
            "git_branch": git("rev-parse", "--abbrev-ref", "HEAD"),
            "models_py_sha256": data.sha256_of(ROOT / model_file),
            "models_py_locally_modified": git("status", "--porcelain", "--", model_file) != "",
        },
        "sampling": {**settings, "sampler": "NUTS (PyMC)", "mcmc_seed": args.seed},
        "interval": f"equal-tailed {validation.RECOVERY_LEVEL:.0%}: posterior quantiles 0.05 and 0.95",
        "diagnostics": {
            "criteria": {"divergences": 0, "r_hat_max": diagnostics.RHAT_MAX, "ess_min": diagnostics.ESS_MIN,
                         "variables": everything, "source": "diagnostics.py (team)"},
            "checks": checks,
            "all_checks_passed": all(checks.values()),
            **stats,
            "max_tree_depth_limit": diagnostics.MAX_TREEDEPTH,
            "worst": {v: {k: (float(x) if isinstance(x, (int, float, np.floating)) else x) for k, x in r.items()}
                      for v, r in worst.round(4).to_dict("index").items()},
        },
        "runtime_seconds": round(runtime, 1),
        "software": {"python": platform.python_version(), "platform": platform.platform(),
                     "pymc": pm.__version__, "arviz": az.__version__, "numpy": np.__version__,
                     "pandas": pd.__version__},
        "outputs": [str(p.relative_to(ROOT)) if p.resolve().is_relative_to(ROOT) else str(p) for p in
                    (trace_path, out / f"{NAME}_summary.csv", out / f"{NAME}_run.json",
                     out / "figures" / f"{NAME}_posteriors.pdf")],
    }
    (out / f"{NAME}_run.json").write_text(json.dumps(record, indent=2) + "\n", newline="\n")

    diagnostics.print_report("Initial recovery fit", idata, validation.RECOVERY_PARAMS, LATENT)
    print(f"\nrun time {runtime:.1f} s; in this dataset: realised scatter {realised_sigma:.3f}, "
          f"least-squares alpha {realised_ls['alpha']:.3f}, gamma {realised_ls['gamma']:.3f}")
    print(summary.round(3).to_string(index=False))
    print(f"\nwrote {', '.join(record['outputs'])}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
