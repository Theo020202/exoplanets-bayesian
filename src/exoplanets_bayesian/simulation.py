"""Synthetic planet samples drawn from the hierarchical mass-radius model.

Generative model (natural logarithms, Earth units)::

    ln R_true     ~ Uniform(ln r_min, ln r_max)          # log-uniform true radii
    ln M_true     = alpha + gamma * ln R_true + epsilon,   epsilon ~ Normal(0, sigma^2)
    (m_err, r_err) = one (m_err, r_err) pair of the real sample, drawn with
                     replacement, times (m_err_scale, r_err_scale)
    m_obs         ~ Normal(M_true, m_err^2)               # linear mass
    r_obs         ~ Normal(R_true, r_err^2)               # linear radius

``sigma`` is the intrinsic scatter in log mass; ``m_err`` and ``r_err`` are
measurement uncertainties in linear units. True values are always positive;
observed values are kept exactly as drawn (negative ``m_obs`` included, no
clipping, no cut on ``r_obs``).

Observations and truth are kept apart: :func:`load_synthetic_observations`
returns only what a real catalogue would contain, :func:`load_synthetic_truth`
the matching true values. The generating configuration is in a JSON file next
to them (:func:`load_synthetic_config`).

Typical use::

    from exoplanets_bayesian import simulation
    obs = simulation.load_synthetic_observations()   # data/simulated/, no truth columns
    truth = simulation.load_synthetic_truth()        # matched to obs by sim_id
    params = simulation.load_synthetic_config()["parameters"]   # alpha, gamma, sigma
"""

from __future__ import annotations

import json
import math
import platform
from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd

from exoplanets_bayesian import data

SIM_DIR = data.PROJECT_ROOT / "data" / "simulated"
OBS_FILE = "synthetic_observations.csv"
TRUTH_FILE = "synthetic_truth.csv"
CONFIG_FILE = "synthetic_config.json"

# Same core modelling columns and units as data/processed/planet_sample.csv.
OBS_COLUMNS = {
    "sim_id": "1-based identifier of the synthetic planet; matches the truth file",
    "name": "synthetic label (SIM-...), not a real planet",
    "m_obs": "simulated observed mass [M_earth], linear, may be <= 0",
    "m_err": "measurement 1-sigma mass uncertainty [M_earth], > 0",
    "r_obs": "simulated observed radius [R_earth], linear",
    "r_err": "measurement 1-sigma radius uncertainty [R_earth], > 0",
}
TRUTH_COLUMNS = {
    "sim_id": "1-based identifier, matches the observations file",
    "name": "synthetic label (SIM-...)",
    "m_true": "true mass [M_earth], > 0",
    "r_true": "true radius [R_earth], > 0",
    "error_source_row": "source_row of the real planet whose (m_err, r_err) pair was used (before scaling)",
}

DRAW_ORDER = (
    "ln_r_true = uniform(ln r_min, ln r_max, n)",
    "epsilon = normal(0, sigma, n)",
    "error_pair_index = integers(0, n_pairs, n)",
    "m_obs = normal(m_true, m_err)",
    "r_obs = normal(r_true, r_err)",
)


@dataclass(frozen=True)
class SimulationConfig:
    """Generating choices. Defaults are the illustrative reference configuration.

    The defaults are simulation choices, not fitted values or estimates from
    Wolfgang, Rogers & Ford (2016).
    """

    n_planets: int = 42
    alpha: float = math.log(3.0)  # mean of ln M at R = 1 R_earth; exp(alpha) is the median mass there
    gamma: float = 1.3
    sigma: float = 0.3  # intrinsic scatter in ln M
    seed: int = 42
    r_min: float = 1.0  # R_earth, true radii
    r_max: float = 4.0
    m_err_scale: float = 1.0
    r_err_scale: float = 1.0

    def __post_init__(self):
        problems = []
        for name in ("n_planets", "seed"):
            v = getattr(self, name)
            if isinstance(v, bool) or not isinstance(v, (int, np.integer)):
                problems.append(f"{name} must be an integer, got {v!r}")
        if not problems:
            if self.n_planets < 1:
                problems.append("n_planets must be >= 1")
            if self.seed < 0:
                problems.append("seed must be >= 0")
        for name in ("alpha", "gamma", "sigma", "r_min", "r_max", "m_err_scale", "r_err_scale"):
            v = getattr(self, name)
            if isinstance(v, bool) or not isinstance(v, (int, float, np.floating, np.integer)) or not math.isfinite(v):
                problems.append(f"{name} must be a finite number, got {v!r}")
        if not problems:
            if self.sigma < 0:
                problems.append("sigma must be >= 0")
            if not 0 < self.r_min < self.r_max:
                problems.append("need 0 < r_min < r_max")
            if self.m_err_scale <= 0 or self.r_err_scale <= 0:
                problems.append("error scales must be > 0")
        if problems:
            raise ValueError("invalid simulation configuration: " + "; ".join(problems))


def median_mass(r, alpha: float, gamma: float):
    """Conditional median of M_true given R_true: exp(alpha) * R^gamma."""
    return np.exp(alpha) * np.asarray(r, dtype=float) ** gamma


def mean_mass(r, alpha: float, gamma: float, sigma: float):
    """Conditional mean of M_true given R_true: exp(alpha + sigma^2 / 2) * R^gamma."""
    return np.exp(alpha + 0.5 * sigma**2) * np.asarray(r, dtype=float) ** gamma


def empirical_error_pairs(sample: pd.DataFrame) -> pd.DataFrame:
    """The (source_row, m_err, r_err) pairs of a planet sample, checked to be finite and > 0."""
    pairs = sample[["source_row", "m_err", "r_err"]].reset_index(drop=True)
    err = pairs[["m_err", "r_err"]].to_numpy(dtype=float)
    if len(pairs) == 0 or not (np.isfinite(err).all() and (err > 0).all()):
        raise ValueError("error pairs must be non-empty, finite and > 0")
    return pairs


def simulate(config: SimulationConfig, error_pairs: pd.DataFrame) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Draw one synthetic sample. Returns ``(observations, truth)``, aligned row by row.

    Random numbers come from ``numpy.random.default_rng(config.seed)`` in the
    order given by :data:`DRAW_ORDER`. Exactly ``config.n_planets`` planets
    are returned; nothing is filtered or redrawn.
    """
    pairs = empirical_error_pairs(error_pairs)
    n = config.n_planets
    rng = np.random.default_rng(config.seed)

    r_true = np.exp(rng.uniform(math.log(config.r_min), math.log(config.r_max), n))
    epsilon = rng.normal(0.0, config.sigma, n)
    m_true = np.exp(config.alpha + config.gamma * np.log(r_true) + epsilon)
    idx = rng.integers(0, len(pairs), n)
    m_err = pairs["m_err"].to_numpy(dtype=float)[idx] * config.m_err_scale
    r_err = pairs["r_err"].to_numpy(dtype=float)[idx] * config.r_err_scale
    m_obs = rng.normal(m_true, m_err)
    r_obs = rng.normal(r_true, r_err)

    sim_id = np.arange(1, n + 1)
    width = max(3, len(str(n)))
    names = [f"SIM-{i:0{width}d}" for i in sim_id]
    obs = pd.DataFrame({"sim_id": sim_id, "name": names, "m_obs": m_obs, "m_err": m_err, "r_obs": r_obs, "r_err": r_err})
    truth = pd.DataFrame({
        "sim_id": sim_id, "name": names, "m_true": m_true, "r_true": r_true,
        "error_source_row": pairs["source_row"].to_numpy()[idx],
    })
    return obs, truth


def _relative(path: Path) -> str:
    path = Path(path).resolve()
    try:
        return path.relative_to(data.PROJECT_ROOT).as_posix()
    except ValueError:
        return str(path)


def provenance(config: SimulationConfig, error_source: Path, n_pairs: int) -> dict:
    """Configuration and provenance record. Contains no timestamps, so it is reproducible."""
    return {
        "description": "SYNTHETIC planets drawn from the model below; not observations of real planets.",
        "files": {"observations": OBS_FILE, "truth": TRUTH_FILE},
        "model": {
            "logarithm": "natural",
            "units": "M_earth, R_earth",
            "relation": "ln M_true = alpha + gamma ln R_true + epsilon, epsilon ~ Normal(0, sigma^2)",
            "measurement": "m_obs ~ Normal(M_true, m_err^2), r_obs ~ Normal(R_true, r_err^2), linear units",
            "conditional_median_mass": "exp(alpha) R^gamma",
            "conditional_mean_mass": "exp(alpha + sigma^2/2) R^gamma",
        },
        "parameters": {"alpha": config.alpha, "gamma": config.gamma, "sigma": config.sigma},
        "n_planets": config.n_planets,
        "seed": config.seed,
        "true_radius_distribution": {"type": "log-uniform", "r_min": config.r_min, "r_max": config.r_max},
        "measurement_uncertainties": {
            "source": _relative(error_source),
            "source_sha256": data.sha256_of(error_source),
            "n_source_pairs": n_pairs,
            "method": "(m_err, r_err) pairs of the real sample, resampled jointly with replacement, then scaled",
            "m_err_scale": config.m_err_scale,
            "r_err_scale": config.r_err_scale,
        },
        "selection": "none: exactly n_planets generated; true radii bounded by construction, no cut on r_obs",
        "rng": {"generator": "numpy.random.default_rng", "bit_generator": "PCG64", "draw_order": list(DRAW_ORDER)},
        "software": {"python": platform.python_version(), "numpy": np.__version__, "pandas": pd.__version__},
    }


def config_from_record(record: dict) -> SimulationConfig:
    """Rebuild the :class:`SimulationConfig` stored in a :func:`provenance` record."""
    radii, errors = record["true_radius_distribution"], record["measurement_uncertainties"]
    return SimulationConfig(
        n_planets=record["n_planets"], seed=record["seed"], **record["parameters"],
        r_min=radii["r_min"], r_max=radii["r_max"],
        m_err_scale=errors["m_err_scale"], r_err_scale=errors["r_err_scale"],
    )


def write_simulation(obs: pd.DataFrame, truth: pd.DataFrame, record: dict, out_dir: Path = SIM_DIR) -> dict:
    """Write observations, truth and the configuration JSON (with output hashes) to ``out_dir``."""
    out_dir = Path(out_dir)
    if out_dir.resolve() in (data.RAW_DIR.resolve(), data.PROCESSED_DIR.resolve()):
        raise ValueError(f"refusing to write synthetic data into {out_dir}; real data lives there")
    out_dir.mkdir(parents=True, exist_ok=True)
    obs.to_csv(out_dir / OBS_FILE, index=False, lineterminator="\n")
    truth.to_csv(out_dir / TRUTH_FILE, index=False, lineterminator="\n")
    record = {**record, "output_sha256": {f: data.sha256_of(out_dir / f) for f in (OBS_FILE, TRUTH_FILE)}}
    (out_dir / CONFIG_FILE).write_text(json.dumps(record, indent=2) + "\n", newline="\n")
    return record


def validate_synthetic_observations(obs: pd.DataFrame) -> None:
    """Raise ``ValueError`` unless ``obs`` is a well-formed synthetic observations table.

    Checks structure only (columns, finite values, positive errors, unique
    identifiers); the real-catalogue selection rules do not apply here.
    """
    if list(obs.columns) != list(OBS_COLUMNS):
        raise ValueError(f"expected columns {list(OBS_COLUMNS)}, got {list(obs.columns)}")
    problems = []
    num = obs[["m_obs", "m_err", "r_obs", "r_err"]].to_numpy(dtype=float)
    if not np.isfinite(num).all():
        problems.append("non-finite values")
    if not ((obs["m_err"] > 0) & (obs["r_err"] > 0)).all():
        problems.append("non-positive measurement uncertainty")
    if obs["sim_id"].duplicated().any() or obs["name"].duplicated().any():
        problems.append("duplicate identifiers")
    if problems:
        raise ValueError("synthetic observations invalid: " + "; ".join(problems))


def load_synthetic_observations(path: Path = SIM_DIR / OBS_FILE) -> pd.DataFrame:
    """Load simulated observations only (``m_obs``, ``m_err``, ``r_obs``, ``r_err``), no truth."""
    path = Path(path)
    if not path.exists():
        raise FileNotFoundError(f"{path} not found. Generate it from the repository root with:\n"
                                "  python scripts/02_generate_synthetic_data.py")
    obs = pd.read_csv(path, dtype={"name": str})
    validate_synthetic_observations(obs)
    return obs


def load_synthetic_truth(path: Path = SIM_DIR / TRUTH_FILE) -> pd.DataFrame:
    """Load the true masses and radii matching :func:`load_synthetic_observations` by ``sim_id``."""
    truth = pd.read_csv(path, dtype={"name": str})
    if list(truth.columns) != list(TRUTH_COLUMNS):
        raise ValueError(f"expected columns {list(TRUTH_COLUMNS)}, got {list(truth.columns)}")
    if not ((truth["m_true"] > 0) & (truth["r_true"] > 0)).all():
        raise ValueError("true masses and radii must be > 0")
    return truth


def load_synthetic_config(path: Path = SIM_DIR / CONFIG_FILE) -> dict:
    """Load the generating configuration and provenance record."""
    return json.loads(Path(path).read_text())
