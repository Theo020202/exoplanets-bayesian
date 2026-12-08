"""Final parameter-recovery campaign (WP1): 3 uncertainty scenarios x 300 paired datasets.

Design: replicate j = 1..300 is one synthetic dataset of 42 planets with alpha = ln 3, gamma = 1.3,
sigma = 0.3 and true radii log-uniform in 1-4 R_earth, generated in memory with data seed 1000 + j
by the shared generator (simulation.py). The scenarios multiply both m_err and r_err (reported
uncertainties and drawn noise) by 0.5, 1 or 2; the same j shares the true planets, the
uncertainty-pair sources and the standardised noise draws across scenarios (paired). Each dataset
is fitted with the shared model (models.fit_model, team priors unchanged), MCMC seed 2000 + j,
4 chains x 1000 draws after 1000 tuning steps, target_accept = 0.95. Only m_obs, m_err, r_obs,
r_err reach the model; the truth is used only for the comparison.

The canonical result set results/recovery_final/ was consolidated from earlier executions of this
design (see its config.json, "provenance" and "attempt_history"): 890 fits run before and 10 run
after the shared model's initialisation fix (commit 43a019e). Its records keep their original
fingerprints and are referenced through manifest.csv; they are not relabelled as made by the
current code. A fresh execution uses the current code throughout and need not reproduce them
bit for bit.

Run from the repository root:

    python scripts/10_recovery_campaign.py
        verify the canonical result set (record hashes against manifest.csv, specs against the
        design) and rewrite its tables; no fitting, a few seconds
    python scripts/10_recovery_campaign.py --out results/recovery_rerun --replicates 1
        pilot of a fresh execution: j = 1 of each scenario
    python scripts/10_recovery_campaign.py --out results/recovery_rerun --jobs 2
        fresh execution of all 900 fits with the current code, 2 fits at a time (about 1 h);
        resumable: a record is reused only if its fingerprint matches, a record from another
        configuration stops the run; failures are recorded and never retried

Writes, in the output folder: config.json (design; for a fresh execution written before the
first fit), fits/<fit_id>.json (one record per fit), fits.csv (fit x parameter), counts.csv,
flagged_fits.csv, summary_completed.csv, summary_acceptable.csv, paired_differences.csv and
run.json (command, git commit, source hashes, software, counts per invocation). Traces:
results/traces/<output folder name>/<fit_id>.nc (ignored by Git). Figures: scripts/09 --only final.
"""

from __future__ import annotations

import argparse
import json
import os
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

FINAL = ROOT / "results" / "recovery_final"
REPLICATES = validation.EXTENDED_REPLICATES  # 300
SAMPLING = {"draws": 1000, "tune": 1000, "chains": 4, "target_accept": models.TARGET_ACCEPT}
SOURCES = ["src/exoplanets_bayesian/models.py", "src/exoplanets_bayesian/simulation.py",
           "src/exoplanets_bayesian/validation.py", "src/exoplanets_bayesian/diagnostics.py",
           "src/exoplanets_bayesian/data.py", "scripts/10_recovery_campaign.py"]


def git(*args) -> str:
    try:
        return subprocess.run(["git", *args], cwd=ROOT, capture_output=True, text=True, check=True).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unavailable"


def rel(path: Path) -> str:
    path = Path(path).resolve()
    return str(path.relative_to(ROOT)) if path.is_relative_to(ROOT) else str(path)


def software() -> dict:
    return {"python": platform.python_version(), "platform": platform.platform(), "pymc": pm.__version__,
            "arviz": az.__version__, "numpy": np.__version__, "pandas": pd.__version__}


def design() -> dict:
    """The campaign design, estimators, criteria and summary methods (stored in config.json)."""
    base = simulation.SimulationConfig()
    return {
        "type": "fixed-parameter recovery at one generating setting (not simulation-based calibration)",
        "replicates": REPLICATES,
        "replicate_meaning": f"j = 1..{REPLICATES} indexes one synthetic dataset; the same j is used in every scenario",
        "scenarios": validation.CAMPAIGN_SCENARIOS,
        "scale_applies_to": "m_err and r_err: the reported uncertainties and the standard deviations of the drawn noise",
        "data_seed": f"{validation.DATA_SEED_OFFSET} + j",
        "mcmc_seed": f"{validation.MCMC_SEED_OFFSET} + j (same in every scenario)",
        "pairing": "same data seed in all scenarios: identical true planets, uncertainty-pair sources and standardised noise draws",
        "generator": {k: v for k, v in asdict(base).items() if k not in ("seed", "m_err_scale", "r_err_scale")},
        "true_radius_distribution": "ln R_true ~ Uniform(ln 1, ln 4): mean ln 2, sd 0.40",
        "observational_selection": "none simulated: every generated planet is kept",
        "model": "models.fit_model (model with intrinsic scatter), team priors unchanged",
        "model_priors": models.PRIORS,
        "radius_prior_mismatch": "model prior ln R_true ~ Normal(ln 2, 0.5) differs from the generator's log-uniform 1-4 R_earth "
                                 "(same centre, sd 0.5 vs 0.40, 17 % prior mass outside 1-4 R_earth)",
        "sampling": {**SAMPLING, "sampler": "NUTS (PyMC)"},
        "model_input": "only m_obs, m_err, r_obs, r_err (validation.model_input); truth used only for the comparison",
        "estimators": {"point": "posterior mean (summaries); posterior median also recorded",
                       "interval": "equal-tailed 90 %: posterior quantiles 0.05 and 0.95, all chains pooled",
                       "inclusion": "q05 <= true <= q95"},
        "diagnostic_criteria": {
            "primary (acceptable)": f"0 divergences, R-hat < {diagnostics.RHAT_MAX} (unrounded), bulk and tail ESS > "
                                    f"{diagnostics.ESS_MIN} for alpha, gamma, sigma and all latent per-planet variables "
                                    "(diagnostics.py)",
            "secondary (recorded, not used for acceptability)": "no draws at max tree depth 10; min BFMI > 0.3",
            "variables_checked": list(validation.RECOVERY_PARAMS) + list(validation.LATENT),
        },
        "summary_methods": {
            "denominators": "all completed fits; separately the diagnostically acceptable fits; failed fits are "
                            "counted, never treated as interval misses",
            "mean_error": "mean of (posterior mean - true), SE = sd/sqrt(n)",
            "rmse": "sqrt(mean squared error of the posterior mean), SE by the delta method SE(MSE)/(2 RMSE)",
            "mean_width": "mean of q95 - q05, SE = sd/sqrt(n)",
            "inclusion": "k/n, binomial SE sqrt(p(1-p)/n), 95 % Wilson interval",
            "scenario_comparison": "paired by replicate: mean difference of |error| and width versus the reference "
                                   "scenario, SE of the paired differences (n = datasets, not fits)",
        },
        "retry_policy": "none in a fresh execution: every first attempt is kept; a failed fit is recorded and not re-run",
    }


def fit_inputs() -> dict:
    """Everything a fit depends on besides its own spec; part of each fit's fingerprint."""
    return {
        "sampling": SAMPLING, "generator": design()["generator"], "priors": models.PRIORS,
        "planet_sample_sha256": data.sha256_of(data.SAMPLE_PATH),
        "models_py_sha256": data.sha256_of(ROOT / "src/exoplanets_bayesian/models.py"),
        "simulation_py_sha256": data.sha256_of(ROOT / "src/exoplanets_bayesian/simulation.py"),
    }


def spec_key(rec: dict) -> tuple:
    return tuple(rec[k] for k in ("scenario", "error_scale", "replicate", "data_seed", "mcmc_seed"))


def verify_consolidated(out: Path) -> tuple[list[dict], pd.DataFrame, dict]:
    """Records of a consolidated result set, checked against manifest.csv and the design."""
    manifest = pd.read_csv(out / "manifest.csv")
    config = json.loads((out / "config.json").read_text())
    if config["design"] != json.loads(json.dumps(design())):
        raise SystemExit(f"{out / 'config.json'} records a different design than this script")
    plan = validation.campaign_plan(REPLICATES)
    if len(manifest) != len(plan) or manifest["record_sha256"].isna().any():
        raise SystemExit("manifest.csv does not list one record per planned dataset")
    records, problems = [], []
    by_key = {spec_key(f): f for f in plan}
    for row in manifest.itertuples(index=False):
        path = out / row.record
        if data.sha256_of(path) != row.record_sha256:
            problems.append(f"{row.record}: SHA-256 differs from manifest.csv")
            continue
        rec = json.loads(path.read_text())
        if rec["fit_id"] != row.fit_id or spec_key(rec) not in by_key:
            problems.append(f"{row.record}: spec not in the design")
        records.append(rec)
    if problems or len({spec_key(r) for r in records}) != len(plan):
        raise SystemExit("consolidated result set failed verification:\n  " + "\n  ".join(problems[:10]))
    order = {spec_key(f): i for i, f in enumerate(plan)}
    return sorted(records, key=lambda r: order[spec_key(r)]), manifest, config


def write_summaries(out: Path, records: list[dict], manifest: pd.DataFrame | None, config: dict) -> dict:
    """fits.csv, counts.csv, flagged_fits.csv, summaries and paired differences from the records."""
    table = validation.campaign_table(records)
    if manifest is not None:
        src = manifest.set_index("fit_id")
        table.insert(1, "source", table["fit_id"].map(src["source"]))
        table["trace"] = table["fit_id"].map(src["trace"])
    table.round(6).to_csv(out / "fits.csv", index=False, lineterminator="\n")
    fits = table.drop_duplicates("fit_id")
    earlier_failed = pd.Series([a["scenario"] for a in config.get("attempt_history", [])], dtype=object).value_counts()
    rows = []
    for scenario, g in fits.groupby("scenario", sort=False):
        done = g["status"] == "completed"
        ok = done & g["acceptable"].fillna(False).astype(bool)
        rows.append({"scenario": scenario, "planned_datasets": REPLICATES, "datasets_with_record": len(g),
                     "completed": int(done.sum()), "failed": int((~done).sum()), "acceptable": int(ok.sum()),
                     "flagged": int((done & ~ok).sum()),
                     "execution_attempts": len(g) + int(earlier_failed.get(scenario, 0)),
                     "missing": REPLICATES - len(g)})
    counts = pd.DataFrame(rows)
    counts.to_csv(out / "counts.csv", index=False, lineterminator="\n")
    flagged = fits[(fits["status"] != "completed") | ~fits["acceptable"].fillna(False).astype(bool)]
    flagged[["fit_id", "scenario", "replicate", "status", "divergences", "max_r_hat", "min_ess_bulk", "min_ess_tail",
             "max_tree_depth", "draws_at_max_tree_depth", "min_bfmi"]].to_csv(out / "flagged_fits.csv", index=False,
                                                                             lineterminator="\n")
    for kind, acc in (("completed", False), ("acceptable", True)):
        validation.summarize_campaign(table, planned=REPLICATES, acceptable_only=acc).round(6).to_csv(
            out / f"summary_{kind}.csv", index=False, lineterminator="\n")
    validation.paired_differences(table).round(6).to_csv(out / "paired_differences.csv", index=False, lineterminator="\n")
    return {"datasets": len(fits), "completed": int(counts["completed"].sum()),
            "acceptable": int(counts["acceptable"].sum()), "flagged": int(counts["flagged"].sum()),
            "failed": int(counts["failed"].sum()), "execution_attempts": int(counts["execution_attempts"].sum())}


def execute(out: Path, traces: Path, args, plan: list[dict]) -> tuple[list[dict], dict]:
    """A fresh execution with the current code (resumable, fingerprint-checked)."""
    config_path = out / "config.json"
    cfg = {"design": json.loads(json.dumps(design())), "fits": plan}
    out.mkdir(parents=True, exist_ok=True)
    if config_path.exists():
        if json.loads(config_path.read_text())["design"] != cfg["design"]:
            raise SystemExit(f"{config_path} records a different design; refusing to mix outputs")
    else:
        config_path.write_text(json.dumps(cfg, indent=2) + "\n")
    validation.check_records_dir(out / "fits", plan)
    pairs = simulation.empirical_error_pairs(data.load_sample())
    true_params = {k: getattr(simulation.SimulationConfig(), k) for k in ("alpha", "gamma", "sigma")}
    run_plan = [f for f in plan if f["replicate"] <= (args.replicates or REPLICATES)]

    def fit_fn(sample_obs, seed):
        return models.fit_model(sample_obs, random_seed=seed, progressbar=False, **SAMPLING)

    if args.shard is not None:
        k, m = (int(x) for x in args.shard.split("/"))
        validation.run_campaign(run_plan[k::m], out / "fits", inputs=fit_inputs(), fit_fn=fit_fn, error_pairs=pairs,
                                true_params=true_params, trace_dir=traces,
                                log=lambda msg: print(f"[worker {k + 1}/{m}] {msg}", flush=True))
        return [], cfg
    if args.jobs == 1:
        validation.run_campaign(run_plan, out / "fits", inputs=fit_inputs(), fit_fn=fit_fn, error_pairs=pairs,
                                true_params=true_params, trace_dir=traces, log=lambda msg: print(msg, flush=True))
    else:
        base = [sys.executable, str(ROOT / "scripts" / "10_recovery_campaign.py"), "--out", str(out)]
        if args.replicates:
            base += ["--replicates", str(args.replicates)]
        workers = [subprocess.Popen([*base, "--shard", f"{k}/{args.jobs}"], cwd=ROOT,
                                    env={**os.environ, "PYTHONUNBUFFERED": "1"}) for k in range(args.jobs)]
        if any(w.wait() for w in workers):
            raise SystemExit("a worker failed; rerun the same command to resume")
    records = [json.loads(p.read_text()) for f in plan if (p := out / "fits" / f"{f['fit_id']}.json").exists()]
    return records, cfg


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--out", type=Path, default=FINAL, help="output folder (default: the canonical results/recovery_final)")
    ap.add_argument("--replicates", type=int, default=None, help="fresh execution only: replicates 1..N (pilot: 1)")
    ap.add_argument("--jobs", type=int, default=1, help="fresh execution only: fits run at a time (default 1)")
    ap.add_argument("--shard", default=None, help=argparse.SUPPRESS)  # internal: worker K/N of --jobs N
    args = ap.parse_args()
    out = args.out if args.out.is_absolute() else ROOT / args.out
    traces = ROOT / "results" / "traces" / out.name
    script = Path(sys.argv[0]).resolve()
    command = "python " + " ".join(shlex.quote(str(a)) for a in [rel(script), *sys.argv[1:]])
    if args.replicates is not None and not 1 <= args.replicates <= REPLICATES:
        ap.error(f"--replicates must be in 1..{REPLICATES}")
    start = time.perf_counter()

    if (out / "manifest.csv").exists():  # a consolidated result set: verify, summarise, never fit
        if args.replicates or args.jobs != 1 or args.shard:
            ap.error(f"{rel(out)} is a consolidated result set; fresh executions go to another --out folder")
        records, manifest, config = verify_consolidated(out)
        mode = "verify consolidated records and write summaries (no fitting)"
    else:
        plan = validation.campaign_plan(REPLICATES)
        records, config = execute(out, traces, args, plan)
        if args.shard is not None:
            return 0
        manifest = None
        mode = "fresh execution with the current code"
    counts = write_summaries(out, records, manifest, config)

    run_path = out / "run.json"
    history = json.loads(run_path.read_text())["invocations"] if run_path.exists() else []
    history.append({
        "command": command, "mode": mode, "git_commit": git("rev-parse", "HEAD"),
        "git_branch": git("rev-parse", "--abbrev-ref", "HEAD"),
        "sources": {s: {"sha256": data.sha256_of(ROOT / s), "uncommitted_changes": git("status", "--porcelain", "--", s) != ""}
                    for s in SOURCES},
        "inputs": {"planet_sample.csv": data.sha256_of(data.SAMPLE_PATH)},
        "software": software(), "counts": counts, "runtime_seconds": round(time.perf_counter() - start, 1),
    })
    run_path.write_text(json.dumps({"invocations": history}, indent=2) + "\n")
    print(f"{rel(out)}: {counts}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
