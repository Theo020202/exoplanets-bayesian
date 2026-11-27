"""Run identical-fold predictive evaluation for both mass-radius models."""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from exoplanets_bayesian import data, validation  # noqa: E402


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--tune", type=int, default=1000)
    parser.add_argument("--chains", type=int, default=4)
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--folds", type=int, default=10)
    args = parser.parse_args(argv)

    sample = data.load_sample()
    fold_path = ROOT / "data" / "processed" / "cv_folds.csv"
    if fold_path.exists():
        folds = validation.load_folds(sample, fold_path)
    else:
        folds = validation.make_folds(sample, n_folds=args.folds, seed=args.seed)
        validation.save_folds(sample, folds, fold_path)

    results = validation.cross_validate(
        sample,
        folds,
        draws=args.draws,
        tune=args.tune,
        chains=args.chains,
        seed=args.seed,
    )
    summary = validation.summarize_results(results)

    output_dir = ROOT / "results"
    output_dir.mkdir(parents=True, exist_ok=True)
    results.to_csv(output_dir / "cross_validation_pointwise.csv", index=False, lineterminator="\n")
    summary.to_csv(output_dir / "cross_validation_summary.csv", index=False, lineterminator="\n")

    print(summary.to_string(index=False))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
