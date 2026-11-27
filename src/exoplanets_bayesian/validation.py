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
