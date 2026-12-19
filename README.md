# exoplanets-bayesian

Hierarchical Bayesian inference of the mass–radius relationship of small exoplanets.
Group project for *Bayesian Statistical Methods and Data Analysis*, ETH Zurich, HS2026.

**Team:** Eleni Müller, Theo Mommsen, Louis Laschinger, Mariasole Agazzi

## Project

Small exoplanets with similar radii can have very different masses. We ask how much
intrinsic scatter remains in the mass–radius relation after accounting for measurement
errors, and how reliably a planet's mass can be predicted from its radius. The main
focus is **predictive evaluation**.

- **Data:** 42 planets with radial-velocity masses and observed radii of 1–4 R⊕ from the
  baseline sample of Wolfgang, Rogers & Ford (2016). Noisy negative mass estimates are
  kept; entries with only upper limits are excluded.
- **Model:** hierarchical power law with normal scatter in log mass,
  `ln(M_i/M⊕) ~ N(α + γ ln(R_i/R⊕), σ²)`, with latent true masses and radii and Gaussian
  measurement likelihoods in linear mass and radius. Compared against the same model
  without intrinsic scatter.
- **Fitting and checks:** NUTS in PyMC; trace plots, R̂, effective sample sizes,
  divergences; prior and posterior predictive checks; prior and radius-range sensitivity;
  parameter recovery on simulated data.
- **Predictive evaluation:** 10-fold cross-validation with fixed, saved folds (same folds
  for both models); held-out log predictive density, coverage and width of predictive
  intervals.

## Model interface

The model is in `src/exoplanets_bayesian/models.py` (priors and parametrization are
documented there; the priors are checked by `scripts/03_prior_predictive_check.py`). For
cross-validation, fit on the masses of the training planets and evaluate the held-out
ones. The radii of all planets always stay in the fit.

```python
from exoplanets_bayesian import models
from exoplanets_bayesian.data import load_sample

sample = load_sample()                                    # columns m_obs, m_err, r_obs, r_err
idata = models.fit_model(sample, train_idx, random_seed=1)
m_pred = models.predict_heldout(idata, sample, test_idx, random_seed=2)  # observed held-out masses
```

- `train_idx`, `test_idx`: row positions (0-based) in `sample`; results come back in the
  order of `test_idx`, and a test planet that was part of the fit raises an error.
- `predict_heldout` returns an array (draws × held-out planets) including parameter
  uncertainty, intrinsic scatter, radius uncertainty and the reported mass error.
- `fit_model` and `fit_no_scatter_model` sample with `target_accept=0.95`
  (`models.TARGET_ACCEPT`; PyMC's default 0.8 gave one divergence in the full-sample fit).
  They do not check divergences; look at `idata.sample_stats["diverging"]` for every fit
  (e.g. every fold).
- Used by the cross-validation: `validation.py`, run by `scripts/04_cross_validate_models.py`.

The fitted relation (all 42 planets, the same sampler settings and seed as scripts 04
and 05) is made with:

```text
python scripts/06_mass_radius_relation.py
```

It prints the posterior of α, γ, σ and the typical mass at 1, 2 and 4 R⊕, and writes
`results/figures/mass_radius_relation.pdf` (median relation, its 90% band and the 90%
range for a single planet over the measurements), `results/figures/prior_vs_posterior.pdf`,
`results/figures/shrinkage.pdf` (measured vs inferred true mass of the noisiest and the most
precise planets) and `results/figures/scatter_log_vs_linear.pdf` (our scatter, a factor
e^σ, next to a constant scatter in M⊕).

The prior predictive check, `python scripts/03_prior_predictive_check.py`, writes
`results/figures/prior_predictive_check.pdf` (the typical mass for 100 prior draws) and
`results/figures/prior_predictive_measured.pdf` (simulated measured masses, including the
measurement errors, against the real ones). `python scripts/07_funnel.py` (no fit) writes
`results/figures/funnel.pdf`, which shows why the true masses are sampled non-centered.

The model comparison is run with:

```text
python scripts/04_cross_validate_models.py --draws 1000 --tune 1000 --chains 4
```

The first run creates the fixed 10-fold assignment in
`data/processed/cv_folds.csv`. Both models use this same assignment. Results are
written to `results/cross_validation_pointwise.csv` (one row per held-out planet)
and `results/cross_validation_summary.csv` (one row per model). The pointwise
held-out log predictive density is computed as the log of the posterior mean
Normal density of the observed mass, using the reported mass error. The
prediction intervals include parameter uncertainty, radius uncertainty,
intrinsic scatter when present, and mass measurement error.

The visual summary is in `notebooks/03_louis_cross_validation.ipynb`.

## Convergence diagnostics

Both models are fitted to all 42 planets with the cross-validation's sampler
settings, and checked for divergences, R-hat and effective sample size (ESS):

```text
python scripts/05_model_checks.py
```

This one script fits each model once and runs the convergence diagnostics,
the posterior predictive check, the sensitivity analysis and the comparison with
Wolfgang et al. (2016) below.

Thresholds (Vehtari et al. 2021): no divergences, R-hat < 1.01, bulk and tail
ESS > 400. The checks cover the population parameters and all latent per-planet
variables. Results are written to `results/convergence_summary.csv` (R-hat, ESS
and Monte Carlo error per model and parameter), `results/convergence_sampler.csv`
(divergences, tree depth, BFMI, worst R-hat and ESS per model) and the trace plots
`results/figures/trace_scatter_model_alpha_gamma.pdf`, `trace_scatter_model_sigma.pdf`
(model with scatter, split in two for the slides) and `trace_no_scatter_model.pdf`. The
functions are in `src/exoplanets_bayesian/diagnostics.py`; explanations and rank,
ESS and pair plots are in `notebooks/04_eleni_convergence_diagnostics.ipynb`.

## Posterior predictive check

Made by the same script, `scripts/05_model_checks.py`: the observed masses are
replicated from the posterior of both models. Two kinds of replicated data: (a) the same planets with new measurement noise,
which checks the measurement model, and (b) new planets with the same radii drawn
from the population, which checks the power law and the intrinsic scatter. The
real and replicated data are compared with five test statistics (mean, sd and
maximum mass, number of negative masses, and χ² around the median relation) and
their posterior predictive p-values. Results are written to
`results/ppc_p_values.csv`, `results/ppc_intervals.csv` (90% predictive interval of
every planet and whether its real mass is inside) and the figures
`results/figures/ppc_test_statistics.pdf`, `ppc_mass_distribution.pdf` and
`ppc_intervals.pdf`. The functions are in `src/exoplanets_bayesian/diagnostics.py`
as well; explanations are in the same notebook.

## Sensitivity analysis

Also made by `scripts/05_model_checks.py` (it adds 16 fits, about 9 minutes;
`--no-sensitivity` skips it). The model with scatter is fitted again (a) with one
prior changed at a time (`diagnostics.PRIOR_VARIANTS`, passed to
`models.fit_model(..., priors=...)`) and (b) on narrower radius ranges (1–3, 1.5–4,
1–2 and 2–4 R⊕, `diagnostics.RADIUS_RANGES`, fitted with `target_accept=0.95`).
α, γ and σ are compared with the reference fit by their shift, in units of the
reference posterior sd (|shift| < 0.5: robust), and their width ratio. Results are
written to `results/sensitivity_priors.csv`, `results/sensitivity_radius.csv` and
the forest plots `results/figures/sensitivity_priors.pdf` and
`sensitivity_radius.pdf`.

## Comparison with Wolfgang et al. (2016)

Also made by `scripts/05_model_checks.py`, from the same fit (no extra sampling).
Wolfgang et al. found M = 2.7 R^1.3 with a normal scatter of 1.9 M⊕ in linear mass;
our scatter is log-normal, so our posterior is converted to the mean mass and the
standard deviation of the true mass (`diagnostics.mass_moments`) before comparing.
90% level, like all intervals of the model checks. Written to
`results/wolfgang_comparison.csv` (mean mass and scatter at 1, 1.5, 2, 3 and 4 R⊕)
and `results/figures/wolfgang_comparison.pdf` (both relations with the 90% range for
a single planet). Figures use the team colours: measured data blue, model orange,
reference lines dark grey.

## Parameter recovery

The model with scatter is fitted to synthetic datasets with known α, γ, σ to check
that it recovers the generating values: 3 measurement-uncertainty scenarios (×0.5, ×1, ×2)
× 300 paired datasets of 42 planets, same sampler settings and convergence criteria as above.
The saved result set is `results/recovery_final/` (900 completed fits, one per dataset;
records, `manifest.csv`, summary tables, provenance); the traces are in
`results/traces/recovery_final/` (not committed).

```text
# 1. verify the saved records and rebuild the summary tables from them (no fitting, seconds)
python scripts/10_recovery_campaign.py
# 2. fresh inference in a new folder (never into results/recovery_final/)
python scripts/10_recovery_campaign.py --out results/recovery_rerun --replicates 1   # pilot, 3 fits
python scripts/10_recovery_campaign.py --out results/recovery_rerun --jobs 2         # all 900 fits, about 1 h
```

Step 1 checks every record against its SHA-256 in `manifest.csv` and against the design, then
rewrites the tables in `results/recovery_final/`. Step 2 runs new MCMC fits with the current
code (resumable; traces in `results/traces/recovery_rerun/`); it is not needed to use or check
the saved results and need not reproduce them bit for bit. Design, diagnostics, results and
limits are in [data/README.md](data/README.md#parameter-recovery-experiments).

## Presentation figures and slides (Mariasole)

The six figures on Mariasole's slides, made from saved files only (no fitting, a few seconds):

```text
python scripts/09_presentation_figures.py --only talk    # slides 1 and 4
python scripts/09_presentation_figures.py --only final   # slide 5 and backups M4, M5
```

`--only talk` reads `data/processed/planet_sample.csv` and the stored synthetic reference
dataset in `data/simulated/`, and writes `results/figures/mass_radius_observed_talk.pdf`,
`synthetic_truth_talk.pdf` and `synthetic_observations_talk.pdf`. `--only final` reads only
`results/recovery_final/summary_acceptable.csv` and `summary_completed.csv` (no traces) and
writes `recovery_campaign_300_errors_talk.pdf`, `recovery_campaign_300_inclusion_talk.pdf` and
`recovery_campaign_300_widths_talk.pdf`. Mariasole's slide sources, and how they are copied into
the Overleaf presentation, are in [presentation/README.md](presentation/README.md).

## Repository structure

```
exoplanets-bayesian/
├── data/
│   ├── raw/             original downloads, never edited by hand
│   ├── processed/       the final planet sample used for fitting
│   └── simulated/       synthetic planets with known truth, for testing the model
├── notebooks/           exploration, one notebook per person/topic
├── presentation/        Mariasole's slide sources for the Overleaf presentation
├── scripts/             scripts that produce the figures in the report
├── src/exoplanets_bayesian/
│   ├── data.py          loading and selecting the sample
│   ├── simulation.py    synthetic data from the generative model
│   ├── models.py        PyMC models
│   ├── validation.py    predictive checks, cross-validation
│   ├── diagnostics.py   model checks: convergence, predictive check, sensitivity, literature
│   └── plotting.py      shared plot functions
├── results/
│   ├── figures/         figures for the report and presentation
│   └── traces/          MCMC traces (not committed, regenerate locally)
├── tests/               automated tests (run with python -m pytest tests)
├── environment.yml      shared conda environment
└── pyproject.toml       makes src/ importable (you never need to edit it)
```

### How it fits together

Data flows in one direction, from the original catalogue to the figures in the report:

```
data/raw/  →  data/processed/  →  fit models  →  results/traces/  →  results/figures/
```

The three code folders have different jobs:

| Folder | Job | Runs on its own? |
|---|---|---|
| `src/exoplanets_bayesian/` | **The toolbox.** Functions that define *how* things are done: loading the sample, building the PyMC models, cross-validation, plot styles. Written once, used everywhere. | No, it only defines functions |
| `scripts/` | **The final recipes.** Each script uses the toolbox to produce one result for the report, e.g. a figure. Runs top to bottom and always gives the same output. | Yes |
| `notebooks/` | **The scratchpad.** Exploring the data, trying priors, debugging. Allowed to be messy. | Yes, interactively |

Why separate `src/` from the rest? The same model is needed in many places: the main fit,
prior and posterior predictive checks, prior sensitivity, parameter recovery and the
10-fold cross-validation. If each notebook had its own copy, a changed prior would have to
be updated everywhere, and the figures in the report could silently disagree. With
`src/`, the model is defined once and everything uses the same version.

### Where does my work go?

| I want to… | Put it in… |
|---|---|
| look at the data, try an idea, debug | my own notebook in `notebooks/` |
| write code the others will reuse (data loading, a model, a check) | `src/exoplanets_bayesian/` |
| make a figure or table for the report | a script in `scripts/`, saving to `results/figures/` |
| add a downloaded data file | `data/raw/`, and never edit it afterwards |

A typical path: try something in a notebook, move the code that works into `src/`, then
write a short script in `scripts/` that produces the final figure.

### Using the shared code

In any notebook or script, import the toolbox instead of copying code:

```python
from exoplanets_bayesian import data, models, plotting

planets = data.load_sample()
idata = models.fit_model(planets, random_seed=1)
```

Every figure in the report must be reproducible from code in this repository (course
requirement, otherwise we lose 10 points). We keep the final versions in `scripts/`.

## Setup (once per computer)

1. Install [Git](https://git-scm.com) and Anaconda or Miniconda.
2. Clone the repository:
   ```
   git clone https://github.com/Theo020202/exoplanets-bayesian.git
   cd exoplanets-bayesian
   ```
3. Create and activate the environment (in the Anaconda Prompt, from the repository folder):
   ```
   conda env create -f environment.yml
   conda activate exoplanets-bayesian
   ```
4. Set up automatic stripping of notebook outputs (avoids merge conflicts):
   ```
   nbstripout --install
   ```
5. Start Jupyter with `jupyter lab`, or select the `exoplanets-bayesian` environment as
   the Python interpreter / kernel in VS Code.

Shared code is then importable anywhere, e.g. `from exoplanets_bayesian import models`.

If `environment.yml` changes, update with
`conda env update -f environment.yml --prune`.

## Daily workflow

```
git pull                      # before you start: get the others' changes
# ... work ...
git status                    # see what changed
git add <files>
git commit -m "Short description of the change"
git push                      # share your changes
```

## Team rules

- **Pull before you start, push when you stop.**
- **Own notebooks:** name them `NN_name_topic.ipynb`, e.g. `01_theo_data_exploration.ipynb`.
  Do not edit someone else's notebook without asking.
- **Shared code goes into `src/`**, not copied between notebooks.
- **Never edit files in `data/raw/`**; produce processed data with code.
- **No large files:** MCMC traces stay in `results/traces/` and are not committed.
- **Fix the random seeds** so results are reproducible.

## Observational data

The modelling sample is `data/processed/planet_sample.csv`: 42 planets selected from
Table 2 of Wolfgang, Rogers & Ford (2016), extracted from the paper's original arXiv v2
source (arXiv:1504.07557v2). In his pull-request review, Theo reported comparing this
sample with the CDS/VizieR catalogue J/ApJ/825/19 (`ReadMe`, `table2.dat`, `refs.dat`):
the same 42 planets, with identical observed masses, radii and uncertainties. That
comparison is separate from the reference reader corrected afterwards (`read_refs`,
`resolve_refs`), which is tested on artificial files only; running it on the real CDS
`refs.dat` is not yet verified. Every source row's selection decision is in
`data/processed/selection_audit.csv`. Load the sample with
`data.load_sample()`.

Source, selection rules, uncertainty conventions and provenance are documented in
[`data/README.md`](data/README.md). Regenerate the sample, audit and
`results/figures/mass_radius_observed.pdf` from the repository root with:

```
python scripts/01_prepare_observational_data.py
```

## Data sources

- Wolfgang, Rogers & Ford (2016), *Probabilistic Mass–Radius Relationship for
  Sub-Neptune-Sized Planets*, ApJ, 825, 19. VizieR: J/ApJ/825/19.
- NASA Exoplanet Archive, Planetary Systems table.
