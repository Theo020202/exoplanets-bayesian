"""Model checking and predictive evaluation."""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.special import logsumexp
from scipy.stats import norm

from exoplanets_bayesian import models


def make_folds(
    sample: pd.DataFrame,
    *,
    n_folds: int = 10,
    seed: int = 2026,
) -> list[np.ndarray]:
    """Create reproducible, balanced folds of row positions."""
    if n_folds < 2:
        raise ValueError("n_folds must be at least 2")
    if n_folds > len(sample):
        raise ValueError("n_folds cannot exceed the number of rows")

    positions = np.random.default_rng(seed).permutation(len(sample))
    return [np.asarray(fold, dtype=int) for fold in np.array_split(positions, n_folds)]


def save_folds(sample: pd.DataFrame, folds: list[np.ndarray], path: Path) -> None:
    """Save fold assignments together with stable sample identities."""
    positions = np.concatenate(folds)
    if sorted(positions.tolist()) != list(range(len(sample))):
        raise ValueError("folds must cover every sample row exactly once")

    rows = [
        {
            "fold": fold_id,
            "position": int(position),
            "name": sample.iloc[position]["name"],
        }
        for fold_id, test_idx in enumerate(folds)
        for position in test_idx
    ]
    path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows).to_csv(path, index=False, lineterminator="\n")


def load_folds(sample: pd.DataFrame, path: Path) -> list[np.ndarray]:
    """Load and validate saved fold assignments."""
    folds_df = pd.read_csv(path)
    required = {"fold", "position", "name"}
    if not required.issubset(folds_df.columns):
        raise ValueError(f"fold file must contain {sorted(required)}")
    if len(folds_df) != len(sample):
        raise ValueError("fold file does not cover every sample row")
    positions = folds_df["position"].to_numpy(dtype=int)
    if sorted(positions.tolist()) != list(range(len(sample))):
        raise ValueError("fold positions must cover every sample row exactly once")

    for row in folds_df.itertuples(index=False):
        position = int(row.position)
        if row.name != sample.iloc[position]["name"]:
            raise ValueError("fold file does not match the current sample")

    return [
        group["position"].to_numpy(dtype=int)
        for _, group in folds_df.groupby("fold", sort=True)
    ]


def heldout_log_predictive_density(
    sample: pd.DataFrame,
    test_idx: np.ndarray,
    true_mass_draws: np.ndarray,
) -> np.ndarray:
    """Return pointwise log predictive densities for held-out observed masses."""
    observed = sample["m_obs"].to_numpy(dtype=float)[test_idx]
    errors = sample["m_err"].to_numpy(dtype=float)[test_idx]
    if true_mass_draws.ndim != 2 or true_mass_draws.shape[1] != len(test_idx):
        raise ValueError("true_mass_draws must have shape (draws, len(test_idx))")

    log_density = norm.logpdf(
        observed[None, :],
        loc=true_mass_draws,
        scale=errors[None, :],
    )
    return logsumexp(log_density, axis=0) - np.log(true_mass_draws.shape[0])


def predictive_interval_metrics(
    sample: pd.DataFrame,
    test_idx: np.ndarray,
    predictions: np.ndarray,
    *,
    interval: float = 0.90,
) -> dict[str, np.ndarray | float]:
    """Return pointwise predictive intervals and aggregate coverage/width."""
    if not 0 < interval < 1:
        raise ValueError("interval must be between 0 and 1")
    observed = sample["m_obs"].to_numpy(dtype=float)[test_idx]
    tail = (1.0 - interval) / 2.0
    lower, upper = np.quantile(predictions, [tail, 1.0 - tail], axis=0)
    covered = (observed >= lower) & (observed <= upper)
    return {
        "lower": lower,
        "median": np.median(predictions, axis=0),
        "upper": upper,
        "covered": covered,
        "interval_width": upper - lower,
        "coverage": float(np.mean(covered)),
        "mean_interval_width": float(np.mean(upper - lower)),
    }


def _divergences(idata) -> int:
    if "diverging" not in idata.sample_stats:
        return 0
    return int(idata.sample_stats["diverging"].values.sum())


def cross_validate(
    sample: pd.DataFrame,
    folds: list[np.ndarray],
    *,
    draws: int = 1000,
    tune: int = 1000,
    chains: int = 4,
    seed: int = 2026,
) -> pd.DataFrame:
    """Fit both models on identical folds and return one row per held-out planet."""
    all_idx = np.arange(len(sample))
    assigned = np.concatenate(folds)
    if sorted(assigned.tolist()) != list(range(len(sample))):
        raise ValueError("folds must cover every sample row exactly once")

    rows = []
    model_specs = (
        (
            "with_scatter",
            models.fit_model,
            models.predict_heldout,
            models.predict_heldout_true_mass,
        ),
        (
            "without_scatter",
            models.fit_no_scatter_model,
            models.predict_heldout_no_scatter,
            models.predict_heldout_true_mass_no_scatter,
        ),
    )

    for fold_id, test_idx in enumerate(folds):
        train_idx = np.setdiff1d(all_idx, test_idx)
        for model_name, fit_function, predict_function, true_mass_function in model_specs:
            fit_seed = seed + 1000 * fold_id + (0 if model_name == "with_scatter" else 1)
            idata = fit_function(
                sample,
                train_idx,
                draws=draws,
                tune=tune,
                chains=chains,
                random_seed=fit_seed,
                cores=1,
                progressbar=False,
            )
            predictions = predict_function(
                idata,
                sample,
                test_idx,
                random_seed=fit_seed + 100,
            )
            true_mass_draws = true_mass_function(idata, sample, test_idx)
            pointwise_lpd = heldout_log_predictive_density(
                sample,
                test_idx,
                true_mass_draws,
            )
            intervals = predictive_interval_metrics(sample, test_idx, predictions)
            divergences = _divergences(idata)

            for column, position in enumerate(test_idx):
                rows.append(
                    {
                        "fold": fold_id,
                        "model": model_name,
                        "position": int(position),
                        "name": sample.iloc[position]["name"],
                        "m_obs": float(sample.iloc[position]["m_obs"]),
                        "lpd": float(pointwise_lpd[column]),
                        "lower": float(intervals["lower"][column]),
                        "median": float(intervals["median"][column]),
                        "upper": float(intervals["upper"][column]),
                        "covered": bool(intervals["covered"][column]),
                        "interval_width": float(intervals["interval_width"][column]),
                        "divergences": divergences,
                    }
                )

    return pd.DataFrame(rows)


def summarize_results(results: pd.DataFrame) -> pd.DataFrame:
    """Aggregate pointwise cross-validation results by model."""
    required = {"model", "lpd", "covered", "interval_width", "divergences"}
    if not required.issubset(results.columns):
        raise ValueError(f"results must contain {sorted(required)}")
    summary = (
        results.groupby("model", as_index=False)
        .agg(
            total_lpd=("lpd", "sum"),
            mean_lpd=("lpd", "mean"),
            coverage=("covered", "mean"),
            mean_interval_width=("interval_width", "mean"),
        )
    )
    fit_divergences = (
        results[["model", "fold", "divergences"]]
        .drop_duplicates()
        .groupby("model", as_index=False)["divergences"]
        .sum()
        .rename(columns={"divergences": "total_divergences"})
    )
    return summary.merge(fit_divergences, on="model", how="left")


# --------------------------------------------------------------------------
# Parameter recovery on simulated data (work package 1)
# --------------------------------------------------------------------------

RECOVERY_PARAMS = ("alpha", "gamma", "sigma")
RECOVERY_LEVEL = 0.9  # equal-tailed interval between the 0.05 and 0.95 posterior quantiles


def model_input(observations: pd.DataFrame) -> pd.DataFrame:
    """Only the measured columns the shared model reads (m_obs, m_err, r_obs, r_err).

    Identifiers are dropped so that nothing but measurements and their reported
    uncertainties reaches the fit; truth columns are refused outright.
    """
    leaked = {"m_true", "r_true", "error_source_row"} & set(observations.columns)
    if leaked:
        raise ValueError(f"observations contain truth columns {sorted(leaked)}")
    return observations[list(models.COLUMNS)].reset_index(drop=True)


def recovery_summary(idata, true_params: dict, level: float = RECOVERY_LEVEL) -> pd.DataFrame:
    """One row per population parameter: posterior summary against the generating value.

    The credible interval is equal-tailed (posterior quantiles (1 - level)/2 and
    (1 + level)/2 of all chains pooled), as defined in the recovery plan in
    data/README.md. R-hat and bulk/tail ESS come from ArviZ, unrounded.
    """
    import arviz as az

    lo_q, hi_q = (1 - level) / 2, (1 + level) / 2
    diag = az.summary(idata, var_names=list(RECOVERY_PARAMS), kind="diagnostics", round_to="none")
    rows = []
    for name in RECOVERY_PARAMS:
        draws = idata.posterior[name].values.ravel()
        lo, hi = np.quantile(draws, [lo_q, hi_q])
        true = float(true_params[name])
        rows.append({
            "parameter": name,
            "true": true,
            "mean": draws.mean(),
            "median": np.median(draws),
            "sd": draws.std(ddof=1),
            f"q{lo_q * 100:02.0f}": lo,
            f"q{hi_q * 100:02.0f}": hi,
            "width": hi - lo,
            "contains_true": bool(lo <= true <= hi),
            "median_minus_true": np.median(draws) - true,
            "r_hat": diag.loc[name, "r_hat"],
            "ess_bulk": diag.loc[name, "ess_bulk"],
            "ess_tail": diag.loc[name, "ess_tail"],
        })
    return pd.DataFrame(rows)


# --------------------------------------------------------------------------
# Repeated recovery campaign (work package 1)
# --------------------------------------------------------------------------
# Design as documented in data/README.md, "Proposed initial campaign" (provisional: the
# number of replicates is still to be confirmed by the group). Replicate j = 1..30 is one
# independent synthetic dataset; the same j is used in all three uncertainty scenarios, with
# data seed 1000 + j and MCMC seed 2000 + j, so the scenarios are paired: identical true
# planets, uncertainty-pair sources and standardised noise draws, only the error scale differs.

CAMPAIGN_SCENARIOS = {"half": 0.5, "reference": 1.0, "double": 2.0}  # scale of both m_err and r_err
CAMPAIGN_REPLICATES = 30
DATA_SEED_OFFSET = 1000
MCMC_SEED_OFFSET = 2000
LATENT = ("ln_radius_latent", "z", "ln_mass_latent")


def campaign_plan(n_replicates: int = CAMPAIGN_REPLICATES) -> list[dict]:
    """All planned fits, ordered replicate-major (j = 1 for every scenario, then j = 2, ...)."""
    return [
        {"fit_id": f"{name}_j{j:02d}", "scenario": name, "error_scale": scale, "replicate": j,
         "data_seed": DATA_SEED_OFFSET + j, "mcmc_seed": MCMC_SEED_OFFSET + j}
        for j in range(1, n_replicates + 1) for name, scale in CAMPAIGN_SCENARIOS.items()
    ]


def campaign_dataset(fit: dict, error_pairs: pd.DataFrame, base=None):
    """Observations and truth of one campaign fit, generated in memory with the shared generator.

    ``base`` is the generating configuration (default: the reference SimulationConfig with
    alpha = ln 3, gamma = 1.3, sigma = 0.3, 42 planets, true radii log-uniform in 1-4 R_earth);
    only the seed and the two error scales are replaced.
    """
    from dataclasses import replace

    from exoplanets_bayesian import simulation

    base = base or simulation.SimulationConfig()
    config = replace(base, seed=fit["data_seed"], m_err_scale=fit["error_scale"], r_err_scale=fit["error_scale"])
    return simulation.simulate(config, error_pairs), config


def realised_parameters(truth: pd.DataFrame, true_params: dict) -> dict:
    """What this particular draw contains: scatter about the true relation and a least-squares line."""
    x, y = np.log(truth["r_true"]), np.log(truth["m_true"])
    resid = y - true_params["alpha"] - true_params["gamma"] * x
    gamma_ls, alpha_ls = np.polyfit(x, y, 1)
    return {"realised_sigma": float(resid.std(ddof=1)), "ls_alpha": float(alpha_ls), "ls_gamma": float(gamma_ls)}


def fit_record(idata, true_params: dict, level: float = RECOVERY_LEVEL) -> dict:
    """Per-fit results: recovery summary per parameter and fit-level diagnostics.

    Primary criteria (team, diagnostics.py): no divergences, R-hat < RHAT_MAX and bulk and tail
    ESS > ESS_MIN for alpha, gamma, sigma and all latent per-planet variables. Tree depth at the
    limit and BFMI < 0.3 are recorded as secondary flags (listed on Eleni's slide), not used for
    the primary pass/fail.
    """
    from exoplanets_bayesian import diagnostics

    variables = list(RECOVERY_PARAMS) + list(LATENT)
    stats = diagnostics.sampler_stats(idata)
    worst = diagnostics.worst_case(idata, variables)
    checks = diagnostics.check_convergence(idata, variables)
    table = recovery_summary(idata, true_params, level)
    return {
        "parameters": table.to_dict("records"),
        "diagnostics": {
            "divergences": stats["divergences"],
            "max_r_hat": float(worst["max_r_hat"].max()),
            "min_ess_bulk": float(worst["min_ess_bulk"].min()),
            "min_ess_tail": float(worst["min_ess_tail"].min()),
            "max_tree_depth": stats["max_tree_depth"],
            "draws_at_max_tree_depth": stats["draws_at_max_tree_depth"],
            "min_bfmi": stats["min_bfmi"],
            "checks": checks,
            "acceptable": bool(all(checks.values())),
            "secondary_flags": {
                "no draws at max tree depth": stats["draws_at_max_tree_depth"] == 0,
                "min BFMI > 0.3": stats["min_bfmi"] > 0.3,
            },
        },
    }


def fingerprint(obj) -> str:
    """SHA-256 of a JSON-serialisable object (sorted keys): identifies the inputs of one fit."""
    import hashlib
    import json

    return hashlib.sha256(json.dumps(obj, sort_keys=True, default=str).encode()).hexdigest()


def run_campaign(plan: list[dict], records_dir: Path, *, inputs: dict, fit_fn, error_pairs: pd.DataFrame,
                 true_params: dict, trace_dir: Path | None = None, log=print) -> list[dict]:
    """Run every planned fit that has no compatible record yet; write one JSON record per fit.

    ``fit_fn(sample, mcmc_seed)`` returns InferenceData (in the script: models.fit_model with the
    campaign sampling settings). ``inputs`` is everything a fit depends on besides its own spec
    (sampling settings, generating configuration, input and model hashes); together with the
    spec it forms the fit's fingerprint. A record with the same fingerprint is reused; a record
    with a different fingerprint stops the run (outputs from another configuration are never
    overwritten). A trace without a record is an interrupted fit and is redone. Failed fits are
    recorded with their error and not retried (first attempts are preserved).
    """
    import json
    import time
    import traceback

    records_dir = Path(records_dir)
    records_dir.mkdir(parents=True, exist_ok=True)
    if trace_dir is not None:
        Path(trace_dir).mkdir(parents=True, exist_ok=True)
    out = []
    for k, fit in enumerate(plan, start=1):
        fp = fingerprint({"fit": fit, "inputs": inputs})
        path = records_dir / f"{fit['fit_id']}.json"
        if path.exists():
            rec = json.loads(path.read_text())
            if rec.get("fingerprint") != fp:
                raise RuntimeError(f"{path} was produced with a different configuration; "
                                   "move it away or use another output directory")
            out.append(rec)
            continue
        (obs, truth), _ = campaign_dataset(fit, error_pairs)
        rec = {**fit, "fingerprint": fp, "realised": realised_parameters(truth, true_params)}
        start = time.perf_counter()
        try:
            idata = fit_fn(model_input(obs), fit["mcmc_seed"])  # measurements only; truth stays here
            rec.update(fit_record(idata, true_params), status="completed")
            if trace_dir is not None:
                tmp = Path(trace_dir) / f"{fit['fit_id']}.nc.part"
                idata.to_netcdf(tmp)
                tmp.replace(Path(trace_dir) / f"{fit['fit_id']}.nc")
        except Exception as exc:  # recorded, never dropped
            rec.update(status="failed", error=f"{type(exc).__name__}: {exc}", traceback=traceback.format_exc())
        rec["elapsed_seconds"] = round(time.perf_counter() - start, 2)
        tmp = path.with_suffix(".json.part")
        tmp.write_text(json.dumps(rec, indent=2, default=float) + "\n")
        tmp.replace(path)
        out.append(rec)
        d = rec.get("diagnostics", {})
        log(f"[{k}/{len(plan)}] {fit['fit_id']}: {rec['status']}, {rec['elapsed_seconds']:.1f} s"
            + (f", acceptable={d['acceptable']}, div={d['divergences']}, max R-hat={d['max_r_hat']:.4f}, "
               f"min ESS={min(d['min_ess_bulk'], d['min_ess_tail']):.0f}" if d else f", {rec.get('error')}"))
    return out


def campaign_table(records: list[dict]) -> pd.DataFrame:
    """One row per fit and parameter (failed fits keep a row per parameter with empty results)."""
    rows = []
    for rec in records:
        ident = {k: rec[k] for k in ("fit_id", "scenario", "error_scale", "replicate", "data_seed", "mcmc_seed")}
        d = rec.get("diagnostics", {})
        diag = {k: d.get(k) for k in ("divergences", "max_r_hat", "min_ess_bulk", "min_ess_tail",
                                      "max_tree_depth", "draws_at_max_tree_depth", "min_bfmi", "acceptable")}
        params = rec.get("parameters") or [{"parameter": p} for p in RECOVERY_PARAMS]
        for p in params:
            rows.append({**ident, "status": rec["status"], **p, **diag, "elapsed_seconds": rec.get("elapsed_seconds"),
                         **rec.get("realised", {})})
    return pd.DataFrame(rows)


def _wilson(k: int, n: int, z: float = 1.959964) -> tuple[float, float]:
    if n == 0:
        return (float("nan"), float("nan"))
    p = k / n
    centre = (p + z**2 / (2 * n)) / (1 + z**2 / n)
    half = z * np.sqrt(p * (1 - p) / n + z**2 / (4 * n**2)) / (1 + z**2 / n)
    return (centre - half, centre + half)


def summarize_campaign(table: pd.DataFrame, planned: int = CAMPAIGN_REPLICATES, acceptable_only: bool = False) -> pd.DataFrame:
    """Per scenario and parameter: counts, error of the posterior mean, interval width and inclusion.

    Monte Carlo (finite-replicate) uncertainty: standard error sd/sqrt(n) for the mean signed
    error and the mean width; for the RMSE the delta method, SE(RMSE) = SE(MSE) / (2 RMSE) with
    SE(MSE) = sd(error^2)/sqrt(n); for the inclusion rate k/n the binomial standard error and a
    95 % Wilson interval. Denominator n: completed fits, or completed and diagnostically
    acceptable fits if ``acceptable_only``. Failed fits are counted, never treated as misses.
    """
    rows = []
    for (scenario, param), g in table.groupby(["scenario", "parameter"], sort=False):
        attempted = g["fit_id"].nunique()
        done = g[g["status"] == "completed"]
        ok = done[done["acceptable"].astype(bool)]
        use = ok if acceptable_only else done
        n = len(use)
        err = use["mean"] - use["true"]
        inside = int(use["contains_true"].astype(bool).sum())
        mse = float((err**2).mean()) if n else float("nan")
        rmse = float(np.sqrt(mse)) if n else float("nan")
        se_mse = float((err**2).std(ddof=1) / np.sqrt(n)) if n > 1 else float("nan")
        lo, hi = _wilson(inside, n)
        rows.append({
            "scenario": scenario, "parameter": param, "true": float(g["true"].dropna().iloc[0]) if g["true"].notna().any() else float("nan"),
            "planned": planned, "attempted": attempted, "completed": len(done), "acceptable": len(ok),
            "n_used": n, "mean_error": float(err.mean()) if n else float("nan"),
            "se_mean_error": float(err.std(ddof=1) / np.sqrt(n)) if n > 1 else float("nan"),
            "rmse": rmse, "se_rmse": se_mse / (2 * rmse) if n > 1 and rmse > 0 else float("nan"),
            "mean_width": float(use["width"].mean()) if n else float("nan"),
            "se_mean_width": float(use["width"].std(ddof=1) / np.sqrt(n)) if n > 1 else float("nan"),
            "inside": inside, "inclusion": inside / n if n else float("nan"),
            "se_inclusion": float(np.sqrt((inside / n) * (1 - inside / n) / n)) if n else float("nan"),
            "wilson_low": lo, "wilson_high": hi,
        })
    return pd.DataFrame(rows)


def paired_differences(table: pd.DataFrame, reference: str = "reference") -> pd.DataFrame:
    """Paired comparison of each scenario with ``reference``, replicate by replicate.

    Uses only replicates completed in both scenarios. Reports the mean paired difference of the
    absolute error of the posterior mean and of the interval width, with the standard error of
    the paired differences (sd/sqrt(n)); n counts datasets (replicates), not fits.
    """
    done = table[table["status"] == "completed"].assign(abs_error=lambda d: (d["mean"] - d["true"]).abs())
    ref = done[done["scenario"] == reference].set_index(["replicate", "parameter"])
    rows = []
    for scenario in done["scenario"].unique():
        if scenario == reference:
            continue
        other = done[done["scenario"] == scenario].set_index(["replicate", "parameter"])
        both = other.join(ref, lsuffix="", rsuffix="_ref", how="inner")
        for param, g in both.groupby(level="parameter", sort=False):
            n = len(g)
            for q in ("abs_error", "width"):
                dq = g[q] - g[f"{q}_ref"]
                rows.append({"scenario": scenario, "versus": reference, "parameter": param, "quantity": q,
                             "n_pairs": n, "mean_difference": float(dq.mean()),
                             "se": float(dq.std(ddof=1) / np.sqrt(n)) if n > 1 else float("nan")})
    return pd.DataFrame(rows)
