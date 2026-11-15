"""Tests for cross-validation folds and predictive metrics."""

import numpy as np
import pandas as pd
import pytest
from scipy.stats import norm

from exoplanets_bayesian import validation


def sample_frame(n=12):
    return pd.DataFrame(
        {
            "name": [f"P-{i}" for i in range(n)],
            "m_obs": np.linspace(1.0, 3.0, n),
            "m_err": np.full(n, 0.2),
        }
    )


def test_folds_are_reproducible_and_cover_each_row_once():
    sample = sample_frame(42)
    first = validation.make_folds(sample, n_folds=10, seed=2026)
    second = validation.make_folds(sample, n_folds=10, seed=2026)

    assert [fold.tolist() for fold in first] == [fold.tolist() for fold in second]
    positions = np.concatenate(first)
    assert sorted(positions.tolist()) == list(range(len(sample)))


def test_saved_folds_round_trip(tmp_path):
    sample = sample_frame()
    folds = validation.make_folds(sample, n_folds=3, seed=1)
    path = tmp_path / "folds.csv"
    validation.save_folds(sample, folds, path)
    loaded = validation.load_folds(sample, path)

    assert [fold.tolist() for fold in loaded] == [fold.tolist() for fold in folds]


def test_load_folds_rejects_mismatched_sample(tmp_path):
    sample = sample_frame()
    folds = validation.make_folds(sample, n_folds=3, seed=1)
    path = tmp_path / "folds.csv"
    validation.save_folds(sample, folds, path)
    changed = sample.copy()
    changed.loc[0, "name"] = "different"

    with pytest.raises(ValueError, match="does not match"):
        validation.load_folds(changed, path)


def test_pointwise_lpd_matches_manual_log_mean_density():
    sample = sample_frame(2)
    test_idx = np.array([0, 1])
    true_mass_draws = np.array([[1.0, 2.0], [1.2, 2.2]])
    actual = validation.heldout_log_predictive_density(
        sample,
        test_idx,
        true_mass_draws,
    )
    expected = np.log(
        np.mean(
            norm.pdf(
                sample["m_obs"].to_numpy()[None, :],
                loc=true_mass_draws,
                scale=sample["m_err"].to_numpy()[None, :],
            ),
            axis=0,
        )
    )

    assert np.allclose(actual, expected)


def test_predictive_interval_metrics():
    sample = sample_frame(2)
    predictions = np.array(
        [
            [0.0, 1.0],
            [1.0, 2.0],
            [2.0, 3.0],
            [3.0, 4.0],
        ]
    )
    metrics = validation.predictive_interval_metrics(
        sample,
        np.array([0, 1]),
        predictions,
        interval=0.5,
    )

    assert metrics["lower"].shape == (2,)
    assert metrics["upper"].shape == (2,)
    assert 0.0 <= metrics["coverage"] <= 1.0
    assert np.all(metrics["interval_width"] >= 0)
