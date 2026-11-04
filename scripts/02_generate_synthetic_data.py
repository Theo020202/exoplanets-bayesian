"""Generate the synthetic reference dataset (WP1, Data & Simulations).

Run from the repository root:

    python scripts/02_generate_synthetic_data.py                     # reference configuration
    python scripts/02_generate_synthetic_data.py --seed 7 --out-dir /tmp/sim_seed7

Draws planets from the hierarchical model in src/exoplanets_bayesian/simulation.py,
with measurement-uncertainty pairs resampled from data/processed/planet_sample.csv.
Writes data/simulated/synthetic_observations.csv, synthetic_truth.csv and
synthetic_config.json. Unchanged inputs and options give byte-identical files.

Defaults are illustrative simulation choices, not fitted values. Non-default runs
should use --out-dir so the reference dataset is not overwritten.

Exit code 2 means the real sample (source of the uncertainties) is missing;
exit code 1 means an invalid configuration. No outputs are written in either case.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from exoplanets_bayesian import data, simulation  # noqa: E402


def main(argv=None) -> int:
    ref = simulation.SimulationConfig()
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--n-planets", type=int, default=ref.n_planets)
    ap.add_argument("--alpha", type=float, default=ref.alpha, help="mean ln M at R = 1 R_earth (default ln 3)")
    ap.add_argument("--gamma", type=float, default=ref.gamma)
    ap.add_argument("--sigma", type=float, default=ref.sigma, help="intrinsic scatter in ln M")
    ap.add_argument("--seed", type=int, default=ref.seed)
    ap.add_argument("--r-min", type=float, default=ref.r_min, help="lower bound of true radii [R_earth]")
    ap.add_argument("--r-max", type=float, default=ref.r_max, help="upper bound of true radii [R_earth]")
    ap.add_argument("--m-err-scale", type=float, default=ref.m_err_scale)
    ap.add_argument("--r-err-scale", type=float, default=ref.r_err_scale)
    ap.add_argument("--error-source", type=Path, default=data.SAMPLE_PATH, help="real sample providing (m_err, r_err) pairs")
    ap.add_argument("--out-dir", type=Path, default=simulation.SIM_DIR)
    args = ap.parse_args(argv)

    try:
        config = simulation.SimulationConfig(
            n_planets=args.n_planets, alpha=args.alpha, gamma=args.gamma, sigma=args.sigma, seed=args.seed,
            r_min=args.r_min, r_max=args.r_max, m_err_scale=args.m_err_scale, r_err_scale=args.r_err_scale,
        )
        sample = data.load_sample(args.error_source)
    except FileNotFoundError as exc:
        print(f"ERROR: {exc}\nNo outputs were written.", file=sys.stderr)
        return 2
    except ValueError as exc:
        print(f"ERROR: {exc}\nNo outputs were written.", file=sys.stderr)
        return 1

    pairs = simulation.empirical_error_pairs(sample)
    obs, truth = simulation.simulate(config, pairs)
    record = simulation.provenance(config, args.error_source, len(pairs))
    try:
        simulation.write_simulation(obs, truth, record, args.out_dir)
    except ValueError as exc:
        print(f"ERROR: {exc}\nNo outputs were written.", file=sys.stderr)
        return 1

    print(f"Wrote {len(obs)} synthetic planets to {args.out_dir}")
    print(f"  alpha={config.alpha:.6g} gamma={config.gamma:g} sigma={config.sigma:g} seed={config.seed}")
    print(f"  negative m_obs: {int((obs['m_obs'] < 0).sum())}; "
          f"r_obs outside [{config.r_min:g}, {config.r_max:g}]: {int((~obs['r_obs'].between(config.r_min, config.r_max)).sum())}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
