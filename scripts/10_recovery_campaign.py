"""Repeated parameter-recovery campaign (WP1): 3 uncertainty scenarios x 30 paired datasets.

Run from the repository root (about 15 minutes; resumable, completed fits are reused):

    python scripts/10_recovery_campaign.py                  # all 90 fits
    python scripts/10_recovery_campaign.py --replicates 1   # pilot: replicate j = 1 of each scenario

Design (data/README.md, "Proposed initial campaign"; the number of replicates is provisional,
not yet confirmed by the group): replicate j = 1..30 is one synthetic dataset of 42 planets with
alpha = ln 3, gamma = 1.3, sigma = 0.3 and true radii log-uniform in 1-4 R_earth, generated in
memory with data seed 1000 + j. The scenarios multiply both m_err and r_err (reported
uncertainties and drawn noise) by 0.5, 1 or 2; the same j shares the true planets, the
uncertainty-pair sources and the standardised noise draws across scenarios (paired). Each
dataset is fitted with the shared model (models.fit_model, team priors unchanged) using MCMC
seed 2000 + j and the settings of the initial trial (scripts/08): 4 chains x 1000 draws after
1000 tuning steps, target_accept = 0.95. Fits run one after another (each already uses 4 chains).

The initial trial (seed 42, scripts/08) is separate and not part of these 90 fits.

Writes
    results/recovery_campaign/campaign_config.json   design, estimators, interval, criteria and
                                                     summary methods, fixed before the first fit
    results/recovery_campaign/fits/<fit_id>.json     one record per attempted fit (incremental)
    results/recovery_campaign/fits.csv               one row per fit and parameter
    results/recovery_campaign/summary_completed.csv  per scenario and parameter, completed fits
    results/recovery_campaign/summary_acceptable.csv the same, diagnostically acceptable fits only
    results/recovery_campaign/paired_differences.csv scenarios compared replicate by replicate
    results/recovery_campaign/run.json               git commit, source and input hashes,
                                                     software, command, counts, run time
    results/traces/recovery_campaign/<fit_id>.nc     posterior traces (ignored by Git)
"""

from __future__ import annotations

import argparse
import json
import platform
import shlex
import subprocess
import sys
import time
from dataclasses import asdict
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import arviz as az  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
import pymc as pm  # noqa: E402

from exoplanets_bayesian import data, diagnostics, models, simulation, validation  # noqa: E402

OUT = ROOT / "results" / "recovery_campaign"
TRACES = ROOT / "results" / "traces" / "recovery_campaign"
SAMPLING = {"draws": 1000, "tune": 1000, "chains": 4, "target_accept": models.TARGET_ACCEPT}
SOURCES = ["src/exoplanets_bayesian/models.py", "src/exoplanets_bayesian/simulation.py",
           "src/exoplanets_bayesian/validation.py", "src/exoplanets_bayesian/diagnostics.py",
           "src/exoplanets_bayesian/data.py", "scripts/10_recovery_campaign.py"]


def git(*args) -> str:
    try:
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unavailable"


def design() -> dict:
    """Everything decided before the first fit; stored once and checked on every later run."""
    base = simulation.SimulationConfig()
    return {
        "status": "provisional: replicate count and treatment of problematic fits not yet confirmed by the group",
        "plan_source": "data/README.md, 'Proposed initial campaign'",
        "replicates": validation.CAMPAIGN_REPLICATES,
        "replicate_meaning": "j = 1..30 indexes one synthetic dataset; the same j is used in every scenario",
        "scenarios": validation.CAMPAIGN_SCENARIOS,
        "scale_applies_to": "m_err and r_err: the reported uncertainties and the standard deviations of the drawn noise",
        "data_seed": f"{validation.DATA_SEED_OFFSET} + j", "mcmc_seed": f"{validation.MCMC_SEED_OFFSET} + j (same in every scenario)",
        "pairing": "same data seed in all scenarios: identical true planets, uncertainty-pair sources and standardised noise draws",
        "generator": {k: v for k, v in asdict(base).items() if k not in ("seed", "m_err_scale", "r_err_scale")},
        "true_radius_distribution": "ln R_true ~ Uniform(ln 1, ln 4): mean ln 2, sd 0.40",
        "model": "models.fit_model (model with intrinsic scatter), team priors unchanged",
        "model_priors": models.PRIORS,
        "radius_prior_mismatch": "model prior ln R_true ~ Normal(ln 2, 0.5) differs from the generator's log-uniform 1-4 R_earth "
                                 "(same centre, sd 0.5 vs 0.40, 17 % prior mass outside 1-4 R_earth)",
        "sampling": {**SAMPLING, "sampler": "NUTS (PyMC)", "execution": "sequential, one fit at a time"},
        "model_input": "only m_obs, m_err, r_obs, r_err (validation.model_input); truth used only for the comparison",
        "estimators": {"point": "posterior mean (summaries); posterior median also recorded",
                       "interval": "equal-tailed 90 %: posterior quantiles 0.05 and 0.95, all chains pooled",
                       "inclusion": "q05 <= true <= q95"},
        "diagnostic_criteria": {
            "primary (acceptable)": f"0 divergences, R-hat < {diagnostics.RHAT_MAX}, bulk and tail ESS > {diagnostics.ESS_MIN} "
                                    "for alpha, gamma, sigma and all latent per-planet variables (diagnostics.py)",
            "secondary (recorded, not used for acceptability)": "no draws at max tree depth 10; min BFMI > 0.3",
        },
        "summary_methods": {
            "denominators": "completed fits; separately completed and acceptable fits; failed fits counted, never treated as misses",
            "mean_error": "mean of (posterior mean - true), SE = sd/sqrt(n)",
            "rmse": "sqrt(mean squared error of the posterior mean), SE by the delta method SE(MSE)/(2 RMSE)",
            "mean_width": "mean of q95 - q05, SE = sd/sqrt(n)",
            "inclusion": "k/n, binomial SE sqrt(p(1-p)/n), 95 % Wilson interval",
            "scenario_comparison": "paired by replicate: mean difference of |error| and width versus the reference scenario, SE of paired differences",
        },
        "retry_policy": "none: every first attempt is kept; a failed fit is recorded with its error and not re-run",
    }


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--replicates", type=int, default=validation.CAMPAIGN_REPLICATES,
                    help="run replicates 1..N of every scenario (default: all 30)")
    args = ap.parse_args()
    if not 1 <= args.replicates <= validation.CAMPAIGN_REPLICATES:
        ap.error(f"--replicates must be in 1..{validation.CAMPAIGN_REPLICATES}")
    script = Path(sys.argv[0]).resolve()
    script = script.relative_to(ROOT) if script.is_relative_to(ROOT) else script
    command = "python " + " ".join(shlex.quote(str(a)) for a in [script, *sys.argv[1:]])

    OUT.mkdir(parents=True, exist_ok=True)
    plan_design = design()
    config_path = OUT / "campaign_config.json"
    if config_path.exists():
        if json.loads(config_path.read_text())["design"] != json.loads(json.dumps(plan_design)):
            raise SystemExit(f"{config_path} records a different design; refusing to mix outputs")
    else:
        config_path.write_text(json.dumps({"design": plan_design, "fits": validation.campaign_plan()}, indent=2) + "\n")

    sample = data.load_sample()
    pairs = simulation.empirical_error_pairs(sample)
    true_params = {"alpha": simulation.SimulationConfig().alpha, "gamma": simulation.SimulationConfig().gamma,
                   "sigma": simulation.SimulationConfig().sigma}
    inputs = {  # a completed fit is reused only if all of these are unchanged
        "sampling": SAMPLING, "generator": plan_design["generator"], "priors": models.PRIORS,
        "planet_sample_sha256": data.sha256_of(data.SAMPLE_PATH),
        "models_py_sha256": data.sha256_of(ROOT / "src/exoplanets_bayesian/models.py"),
        "simulation_py_sha256": data.sha256_of(ROOT / "src/exoplanets_bayesian/simulation.py"),
    }

    def fit_fn(sample_obs, seed):
        return models.fit_model(sample_obs, random_seed=seed, progressbar=False, **SAMPLING)

    plan = [f for f in validation.campaign_plan() if f["replicate"] <= args.replicates]
    start = time.perf_counter()
    records = validation.run_campaign(plan, OUT / "fits", inputs=inputs, fit_fn=fit_fn, error_pairs=pairs,
                                      true_params=true_params, trace_dir=TRACES)
    runtime = time.perf_counter() - start

    # every record on disk that belongs to the plan (also those from earlier, resumed runs)
    all_records = [json.loads(p.read_text()) for f in validation.campaign_plan()
                   if (p := OUT / "fits" / f"{f['fit_id']}.json").exists()]
    table = validation.campaign_table(all_records)
    table.round(6).to_csv(OUT / "fits.csv", index=False, lineterminator="\n")
    validation.summarize_campaign(table).round(6).to_csv(OUT / "summary_completed.csv", index=False, lineterminator="\n")
    validation.summarize_campaign(table, acceptable_only=True).round(6).to_csv(
        OUT / "summary_acceptable.csv", index=False, lineterminator="\n")
    validation.paired_differences(table).round(6).to_csv(OUT / "paired_differences.csv", index=False, lineterminator="\n")

    status = pd.Series([r["status"] for r in all_records]).value_counts().to_dict()
    run = {
        "command": command,
        "git_commit": git("rev-parse", "HEAD"), "git_branch": git("rev-parse", "--abbrev-ref", "HEAD"),
        "sources": {s: {"sha256": data.sha256_of(ROOT / s), "uncommitted_changes": git("status", "--porcelain", "--", s) != ""}
                    for s in SOURCES},
        "inputs": {"planet_sample.csv": inputs["planet_sample_sha256"]},
        "software": {"python": platform.python_version(), "platform": platform.platform(), "pymc": pm.__version__,
                     "arviz": az.__version__, "numpy": np.__version__, "pandas": pd.__version__},
        "fits_in_this_run": len(plan), "records_on_disk": len(all_records), "status_counts": status,
        "acceptable": int(sum(r.get("diagnostics", {}).get("acceptable", False) for r in all_records)),
        "runtime_seconds_this_run": round(runtime, 1),
        "sum_of_fit_seconds": round(sum(r.get("elapsed_seconds", 0) for r in all_records), 1),
    }
    (OUT / "run.json").write_text(json.dumps(run, indent=2) + "\n")
    print(f"\n{len(all_records)} fit records, status {status}, acceptable {run['acceptable']}; "
          f"this run {runtime / 60:.1f} min. Wrote {OUT.relative_to(ROOT)}/")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
