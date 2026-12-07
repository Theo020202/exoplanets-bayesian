# Data and simulations

**Work package 1 — Data & Simulations**\
**Responsible team member:** Mariasole Agazzi

This file is the reference for work package 1: the observational dataset used by the Bayesian
model, the synthetic data for testing it, the parameter-recovery experiments, the status
of every work-package requirement and the purpose of every file. Project setup and team rules
are in the [root README](../README.md); interactive exploration of the sample is in
[`notebooks/01_mariasole_data_exploration.ipynb`](../notebooks/01_mariasole_data_exploration.ipynb).
This file explains methods, choices, outputs and status.

The observational sample is selected from **Table 2 of Wolfgang, Rogers & Ford (2016), taken
from the paper's original arXiv v2 source**. Theo Mommsen compared the result with the
CDS/VizieR catalogue J/ApJ/825/19 in his pull-request review (see [Not done](#not-done)).

**Contents**

- Observational data: [Using the sample](#using-the-sample) ·
  [Sample summary](#sample-summary-generated) · [Selection criteria](#selection-criteria) ·
  [Measurement uncertainties](#measurement-uncertainties) ·
  [Source and provenance](#source-and-provenance) · [Reproducing](#reproducing) ·
  [Not done](#not-done)
- Simulations: [Synthetic data](#synthetic-data) ·
  [Parameter-recovery experiments](#parameter-recovery-experiments)
- Status and files: [Work package 1: scope and progress](#work-package-1-scope-and-progress) ·
  [File inventory and purpose](#file-inventory-and-purpose)

Results:

| file | content |
|---|---|
| [`processed/planet_sample.csv`](processed/planet_sample.csv) | final sample for the model, original table order |
| [`processed/selection_audit.csv`](processed/selection_audit.csv) | every source row, with the inclusion/exclusion decision and its reason |
| [`../results/figures/mass_radius_observed.pdf`](../results/figures/mass_radius_observed.pdf) | observed mass vs radius with ±1σ error bars, linear axes |
| this file | documentation; the sample summary below is generated from the data |

Simulated planets for testing the model are kept separately in `simulated/`; see
[Synthetic data](#synthetic-data). They are not observations.

## Using the sample

`load_sample(path: Path = SAMPLE_PATH, validate: bool = True) -> pandas.DataFrame`, in
`src/exoplanets_bayesian/data.py`. `SAMPLE_PATH` is `data/processed/planet_sample.csv`, located
relative to the package source. With `validate=True` it raises `ValueError` if any row breaks
the selection rules, and warns if the audit lists unresolved rows. A missing CSV raises
`FileNotFoundError`, with the command that regenerates it.

```python
import sys; sys.path.insert(0, "src")   # from the repository root; not needed with an editable install
from exoplanets_bayesian.data import load_sample

df = load_sample()
m_obs, m_err = df["m_obs"].to_numpy(), df["m_err"].to_numpy()   # Earth masses, linear scale
r_obs, r_err = df["r_obs"].to_numpy(), df["r_err"].to_numpy()   # Earth radii
```

| column | type (as loaded) | meaning | unit |
|---|---|---|---|
| `source_row` | int | 1-based row position in Table 2 | – |
| `name` | string | planet name as printed | – |
| `m_obs` | float | observed mass as reported; **can be ≤ 0** | M⊕ |
| `m_err` | float | reported 1σ mass uncertainty σ_Mobs, > 0 | M⊕ |
| `r_obs` | float | observed radius | R⊕ |
| `r_err` | float | reported 1σ radius uncertainty σ_Robs, > 0 | R⊕ |
| `note_raw`, `note_codes` | string | note as printed (`0,1`) / parsed codes (`0;1`) | – |
| `ref_1`, `ref_mr` | string | "First Reference" and "Mass, Radius Reference": original author-year strings | – |
| `ref_1_text`, `ref_mr_text` | string | `refs.dat` text on the CDS route only (a multiple-code field such as `37,23` gives each text in code order, joined by `; `); empty here | – |

`selection_audit.csv` has one row per source row with `status` (included / excluded /
unresolved), `reason` (first failing rule), the values as printed, and `mass_upper_bound_note`.
That flag is True for rows flagged by notes 4–6 (upper-limit information), whose `m_err` is
not a measurement standard deviation.

## Sample summary (generated)

Generated from the real data by the preparation script; do not edit by hand.

<!-- BEGIN GENERATED SAMPLE SUMMARY: written by scripts/01_prepare_observational_data.py, do not edit -->
Input route: `arxiv`. Package checksums verified against `SOURCE.json`.

| step | rows |
|---|---|
| source table rows | 90 |
| with note 0 (RV baseline) | 62 |
| … and 1 ≤ r_obs ≤ 4 R⊕ | 51 |
| **selected** | **42** (proposal: 42, matches) |
| unresolved | 0 |

| selected sample | min to max | median |
|---|---|---|
| m_obs [M⊕] | -4.6 to 17.2 | |
| m_err [M⊕] | 0.26 to 9.08 | 2.25 |
| r_obs [R⊕] | 1 to 3.88 | |
| r_err [R⊕] | 0.019 to 0.33 | 0.085 |

Retained negative mass estimates: 2; zero mass estimates: 0.

| source_row | name | m_obs [M⊕] | m_err [M⊕] | r_obs [R⊕] | r_err [R⊕] |
|---|---|---|---|---|---|
| 41 | Kepler-100 d | -4.36 | 4.1 | 1.61 | 0.05 |
| 56 | Kepler-113 c | -4.6 | 6.2 | 2.19 | 0.06 |

Rows exactly on a radius boundary:

| source_row | name | r_obs [R⊕] | status | reason |
|---|---|---|---|---|
| 29 | Kepler-68 c | 1 | included | – |
| 63 | Kepler-4 b | 4 | excluded | not_rv_baseline |

Rows not included (first failing rule):

| status: reason | rows |
|---|---|
| excluded: not_rv_baseline | 28 |
| excluded: radius_outside_1_4 | 11 |
| excluded: upper_limit_only (note 4: e_Mobs contains a 2-sigma upper limit, not a measurement standard deviation) | 7 |
| excluded: upper_limit_only (note 5: how the upper limit was obtained: only a 1-sigma upper limit was reported; authors set a 2-sigma limit) | 1 |
| excluded: upper_limit_only (note 6: how the upper limit was obtained: 2-sigma limit interpolated from reported 1- and 3-sigma limits) | 1 |
<!-- END GENERATED SAMPLE SUMMARY -->

These describe the measurements only. No claim about the mass–radius relation is made before
a model is fitted.

## Selection criteria

Implemented once in `src/exoplanets_bayesian/data.py::select_sample`. Rules are applied in
order, and the audit records the first rule a row fails:

1. **Fields parse**, and the given `note_codes` agree with the note text. Otherwise the row is
   *unresolved*.
2. **RV baseline**: the note contains code 0.
3. **Radius**: finite `r_obs` with **1 ≤ r_obs ≤ 4 R⊕, both ends included**.
4. **Upper limits excluded**: rows flagged by notes 4–6 contain upper-limit information and are
   excluded (team decision, following the proposal's "exclude entries with only upper limits").
   Note 4 identifies cases where the mass-uncertainty column `e_Mobs` contains a 2σ upper
   limit rather than a measurement standard deviation. Notes 5 and 6 explain how the
   corresponding upper limits were obtained. Their values stay unchanged in the audit, and the
   upper limits are **never** converted into 1σ errors.
5. **Mass**: finite `m_obs` of any sign. **Negative and zero estimates are retained unchanged**:
   they are noisy measurements, not clipped, shifted or log-transformed.
6. **Uncertainties**: `m_err` and `r_err` finite and > 0.
7. **Unique name** among passing rows. Duplicates would be marked *unresolved*.

The selection is verified by `tests/test_real_data.py`, which parses the unchanged TeX row
excerpt (`table2_original_rows.tex`) with a few lines of its own code, applies the rules above
in this order, and requires agreement with the production result for every one of the 90 rows:
identity and order, inclusion and first failing reason, upper-limit flag and note codes; for
selected rows also the exact m/r values and errors, notes and references; the stage counts; the
negative masses and boundary rows; and byte equality of the stored CSVs with a fresh selection.
The artificial-fixture tests in `tests/test_data.py` cover each rule separately, including
missing values, zero uncertainties, duplicates and unparsable notes.

## Measurement uncertainties

**Documented convention (data).** The online VizieR metadata for J/ApJ/825/19
(https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=J%2FApJ%2F825%2F19) describes ordinary
`e_Mobs` and `e_Robs` values as **1σ uncertainties**. The documented exceptions are rows
flagged by notes 4–6, which contain upper-limit information. Note 4 identifies cases where
`e_Mobs` contains a 2σ upper limit rather than a measurement standard deviation, and notes 5 and
6 explain how the corresponding upper limits were obtained. Those rows are excluded. The paper's
Table 2 notes are consistent with this. In the arXiv v2 source itself (checked 2026-11-03), the
Table 2 header gives M_obs, σ_Mobs in M⊕ and R_obs, σ_Robs in R⊕, and the paper's own
hierarchical model (equation labelled `statmod`) uses σ_Mobs and σ_Robs as the standard
deviations of Gaussian measurement errors: M_ob ~ N(M_t, σ_Mob), R_ob ~ N(R_t, σ_Rob).

The metadata page was consulted online by the team on 2026-11-02. A retry from the analysis
machine the same day returned HTTP 502, so no copy is stored. The observations themselves come
from arXiv v2; the CDS files are not stored here (the comparison with them is described under
[Not done](#not-done)). The table gives one
symmetric uncertainty per quantity, so there are no asymmetric errors to combine.

**Modelling choice (methodological).** We use the reported 1σ values as the standard deviations
of Gaussian measurement likelihoods in linear mass and radius. This is a choice made by our
model, not something the catalogue states. It lets the model use `m_obs ≤ 0` while keeping true
masses positive.

In the figure every point sits at its measured coordinates: a zero mass would lie exactly on
y = 0, and negative masses sit at their actual values.

## Source and provenance

Wolfgang, Rogers & Ford (2016), *Probabilistic Mass–Radius Relationship for Sub-Neptune-Sized
Planets*, ApJ 825, 19, doi:10.3847/0004-637X/825/1/19.

| item | value |
|---|---|
| version | arXiv **1504.07557v2** (https://arxiv.org/abs/1504.07557v2) |
| source archive | https://arxiv.org/src/1504.07557v2, SHA-256 `97ea7f94407a1e3f5826392e3b37736f33a0538c17a508a0b32620fb0ae55d60` (676,338 bytes; **not stored**) |
| member | `MRpdf_accepted.tex`, SHA-256 `22bda0d6a20f6ee8a4b038ef7418a443acf87c15c8a43576d21c6e2e49f7d11b` |
| extraction | `extract_table2.py` (SHA-256 `ef1b42e312a83f9479d304bc19d28bcc1df509ca90ee0bf7f3f50b489906baf1`): reads only the Table 2 row block, strips TeX `\phantom` padding, parses numbers, keeps row order and the author-year references; `---` becomes `null`, never 0 |
| input used | `data/raw/arxiv_wolfgang2016/table2_arxiv_all_rows.json` (all 90 Table 2 rows) |

**Delivered package (`data/raw/arxiv_wolfgang2016/`, four files, all unchanged):**

| file | kind | role |
|---|---|---|
| `table2_original_rows.tex` | original source excerpt: the Table 2 row block exactly as in the TeX | reference for the independent reconciliation test |
| `table2_arxiv_all_rows.json` | extracted representation of those rows | pipeline input |
| `extract_table2.py` | extraction script | repeats the extraction from the arXiv archive |
| `SOURCE.json` | provenance record and hashes | read by `verify_arxiv_package` |

The extraction also writes three derived same-source snapshots: `independent_selected_sample.json`,
`independent_selection_audit.json` and `independent_count_check.json` (an independent selection,
audit and count summary computed from the same rows). They were **deliberately omitted** on
2026-11-04 to avoid duplicating the processed outputs; they are not measurements and were never an
external validation. `SOURCE.json` and `extract_table2.py` are kept unchanged, so `SOURCE.json`
still lists hashes for these three files: it describes the full extraction output, not the
reduced delivery.

**What the hashes in `data/raw/arxiv_wolfgang2016/SOURCE.json` cover:**

- `output_sha256`: the five files the extraction writes, i.e. the two delivered data files
  `table2_arxiv_all_rows.json` and `table2_original_rows.tex` plus the three omitted snapshots.
- `extraction_script_sha256`: `extract_table2.py`.
- Separately, `source_archive_sha256` and `source_member_sha256` cover the original arXiv
  archive and the full TeX member. Neither is in the package.
- `SOURCE.json` itself has **no** hash.

**Verification actually performed:**

- **Checksum check, every run** (`verify_arxiv_package`): both data files and
  `extract_table2.py` must be present and match the hashes recorded in `SOURCE.json`; anything
  missing or changed stops the run. Only the three snapshot names listed in `ARXIV_OMITTED`
  (`data.py`) may be absent; if one of them is present, its hash is checked too. `SOURCE.json`
  itself must be present and well-formed (both hash entries, 64-digit hex values), but having no
  hash of its own it is not protected against edits: changing a file and its recorded hash
  together would not be detected.
- **Selection validation:** the tests described under [Selection criteria](#selection-criteria).
  This is a check against the same source, not an external comparison.
- **Byte-for-byte copy check:** the package was supplied as nine files. Two of them were
  accompanying text notes that no code reads and no checksum covers; they are not delivered
  here. On 2026-11-02, `diff -r` showed that the
  full nine-file copy was identical to the supplied package. On 2026-11-03, `cmp` showed that the
  seven files then delivered were identical to their supplied originals (four are delivered
  since 2026-11-04, see above). This shows the copy is
  faithful. It does not authenticate `SOURCE.json`, which has no hash.
- **Re-extraction check, 2026-11-02 and 2026-11-03:** the archive was downloaded from arXiv and
  its SHA-256 matched `source_archive_sha256`. Rerunning `extract_table2.py` recomputed the
  member hash, which matched `source_member_sha256`, and reproduced all five data files
  byte-for-byte, and `SOURCE.json` too when given the original access date. On 2026-11-03
  this was done with the extraction command under [Reproducing](#reproducing). This check is not part of pipeline runs.
- **Note definitions** were read directly from the TeX source on 2026-11-02:
  - note 0: baseline dataset (RV masses);
  - 1: values unchanged from Weiss & Marcy (2014);
  - 2: TTV mass;
  - 3: Kepler-68 values from Marcy et al. (2014);
  - 4: the σ_Mobs column contains the 2σ upper limit;
  - 5: only a 1σ upper limit was given, and the authors set a 2σ upper limit of 9 M⊕;
  - 6: the 2σ upper limit is interpolated from 1σ and 3σ limits.

  They agree with the CDS ReadMe page (read online through a web reader, not downloaded) and
  with `UPPER_LIMIT_NOTE_MEANING` in `data.py`.
- **Note format** in the source: single codes, comma-separated codes without spaces (`0,1`,
  `2,4`), or blank (9 rows, all non-baseline).

## Reproducing

From the repository root, with the shared environment active:

```bash
python scripts/01_prepare_observational_data.py
```

This reproduces the results **from the stored extracted input**. It needs no network and does
not touch the original arXiv source. It verifies the checksums, selects, validates, then writes
`data/processed/planet_sample.csv`,
`data/processed/selection_audit.csv` and `results/figures/mass_radius_observed.pdf`. It also rewrites
**only** the generated block above. Exit code 2 means inputs are missing; exit code 1 means a
check failed. In both cases nothing is written.

`python -m pytest tests` runs the selection-rule tests (artificial fixtures, written to
temporary folders), the real-data checks and the synthetic-data tests. It writes nothing in the
repository.

**Repeating the extraction itself** is optional and needs network access and Python ≥ 3.10.
Write the output outside the repository so the download is never committed:

```bash
python -I data/raw/arxiv_wolfgang2016/extract_table2.py --output-dir ../wolfgang_repro --access-date 2026-11-02
for f in table2_arxiv_all_rows.json table2_original_rows.tex SOURCE.json; do
  cmp ../wolfgang_repro/$f data/raw/arxiv_wolfgang2016/$f
done
```

The script downloads `https://arxiv.org/src/1504.07557v2` and stops unless its SHA-256 equals
`source_archive_sha256`. It reads only `MRpdf_accepted.tex` and writes the full original output:
the two data files, the three snapshots and `SOURCE.json` (with `--access-date 2026-11-02` it is
byte-identical to the delivered one). Compare the three delivered files as above; the three
`independent_*.json` files are checked through the hashes in that `SOURCE.json`. Copy nothing
back into `data/raw/`, and delete `../wolfgang_repro` afterwards. The normal pipeline neither
needs nor recreates the snapshots.

## Not done

**CDS comparison: done by Theo Mommsen, not repeated here.** In his pull-request review, Theo
reported that he compared `planet_sample.csv` with the VizieR catalogue J/ApJ/825/19 (`ReadMe`,
`table2.dat`, `refs.dat`): the same 42 planets, with identical `m_obs`, `m_err`, `r_obs` and `r_err`
for every selected planet. He also ran the CDS route (`--source cds`), which gave the same sample
and all 90 audit decisions as the arXiv route. This is his reported check; the CDS files are not
stored in this repository (downloads from the analysis machine failed on 2026-11-02 and again on
2026-12-07).

**Not done:**
- The reference reader corrected after that review (`read_refs`, `resolve_refs`: reference codes
  with leading blanks, several codes per field) is tested on artificial fixtures only. It has
  **not** been run on the real CDS `refs.dat` on this machine. References do not enter the
  selection or the fit.
- Comparison with the published ApJ table: NOT VERIFIED.

## Synthetic data

`simulated/` holds **one synthetic reference dataset**: planets drawn from the model we intend
to fit, with known true values. It exists to test the model (e.g. parameter recovery), and is
never mixed with the real sample. Code: `src/exoplanets_bayesian/simulation.py`.

| file | content |
|---|---|
| [`simulated/synthetic_observations.csv`](simulated/synthetic_observations.csv) | what a catalogue would give: `sim_id`, `name` (`SIM-…`), `m_obs`, `m_err`, `r_obs`, `r_err`, same units as `planet_sample.csv` |
| [`simulated/synthetic_truth.csv`](simulated/synthetic_truth.csv) | `m_true`, `r_true` per `sim_id`, and `error_source_row`: the real planet whose uncertainty pair was used |
| [`simulated/synthetic_config.json`](simulated/synthetic_config.json) | generating parameters, seed, radius distribution, uncertainty source and its SHA-256, scale factors, RNG draw order, Python/NumPy/pandas versions, output SHA-256s; no timestamps |

Synthetic planets carry no references or notes: they are not real objects.

### Generative model

Natural logarithms, Earth units:

1. True radius, log-uniform: ln R_true ~ Uniform(ln r_min, ln r_max).
2. True mass: ln M_true = α + γ ln R_true + ε, with ε ~ Normal(0, σ²).
3. Measurement uncertainties: one (m_err, r_err) pair of the real 42-planet sample, drawn
   with replacement and kept together, multiplied by the scale factors.
4. Observations, in **linear** units: m_obs ~ Normal(M_true, m_err²), r_obs ~ Normal(R_true, r_err²).

**Reference configuration** (the stored dataset): 42 planets, α = ln 3, γ = 1.3, σ = 0.3,
seed 42, true radii in [1, 4] R⊕, both error scales 1. These are illustrative simulation
choices, **not** fitted results and not estimates from Wolfgang et al. (2016).

Distinctions that matter when using these files:

- **Truth vs observations.** `load_synthetic_observations()` returns only the observations
  file; the true values are read separately with `load_synthetic_truth()` and matched by
  `sim_id`. Give the model only the observations.
- **Intrinsic scatter vs measurement noise.** σ is scatter of the true masses around the
  relation, in ln M. `m_err` and `r_err` are measurement noise, in linear M⊕ and R⊕. They are
  separate quantities and separately configurable.
- **Median vs mean mass.** exp(α) R^γ is the **conditional median** of M_true at radius R
  (`median_mass`). The conditional **mean** is exp(α + σ²/2) R^γ (`mean_mass`), about 4.6 %
  larger for σ = 0.3.
- **Simulation vs test fixtures.** `simulated/` is the scientific simulation. The unit tests
  use separate, artificial values (`FAKE-…` planets, invented uncertainty pairs) in temporary
  folders only.

Properties of this first experiment:

- Observed values are kept as drawn: negative `m_obs` are retained (2 in the reference
  dataset), nothing is clipped, and no logarithm of `m_obs` is taken.
- Exactly the requested number of planets is generated. True radii lie in [r_min, r_max] by
  construction, but there is **no cut on observed radius**: noisy `r_obs` may fall outside
  1–4 R⊕ (1 planet in the reference dataset). The real sample was selected on observed radius,
  so this is a deliberate simplification. `r_obs` is not forced to be positive either: none of
  the reference or campaign datasets has `r_obs` ≤ 0, but the smallest value in the
  2× error scenario is 0.018 R⊕, so a model should not take the logarithm of `r_obs`.
- The resampled pairs reproduce the empirical distribution of absolute uncertainties in the
  real sample. They do not reproduce every selection effect or every correlation of the real
  data, e.g. between the uncertainties and the true mass or radius.
- The log-uniform distribution of true radii is a choice of this simulation, not the prior on
  latent radii in the shared model, which work package 2 chooses. They differ: the model uses
  ln R_true ~ Normal(ln 2, 0.5), the generator ln R_true ~ Uniform(0, ln 4), which has the same
  centre (ln 2) and a standard deviation of 0.40. The prior puts 17 % of its mass outside
  1–4 R⊕. The mismatch is mild: for the median synthetic planet (r_err/r_obs = 3 %) the prior
  carries about 0.4 % of the precision of the radius measurement, so the latent radii follow the
  data. Only the few planets with large relative radius errors (largest 35 %) are pulled
  noticeably toward ln 2. Recovery therefore tests the model under this mismatch; the run record
  stores the prior used.

### Regenerating and loading

```bash
python scripts/02_generate_synthetic_data.py
```

This reads `processed/planet_sample.csv` (the uncertainty source) and rewrites the three files
in `simulated/`. In the same environment, unchanged inputs and options give byte-identical
files (see the note on platforms below). Every choice is an
option (`--n-planets`, `--alpha`, `--gamma`, `--sigma`, `--seed`, `--r-min`, `--r-max`,
`--m-err-scale`, `--r-err-scale`). For any other configuration, also pass `--out-dir` outside
`data/simulated/` so the reference dataset is not overwritten.

```python
from exoplanets_bayesian import simulation

obs = simulation.load_synthetic_observations()     # sim_id, name, m_obs, m_err, r_obs, r_err
truth = simulation.load_synthetic_truth()          # sim_id, name, m_true, r_true, error_source_row
params = simulation.load_synthetic_config()["parameters"]   # alpha, gamma, sigma
```

Byte-identical regeneration was verified only on macOS 26 (arm64) with Python 3.12.16, NumPy
2.5.4 and pandas 3.1.0, the versions recorded in `synthetic_config.json`. NumPy does not
guarantee identical random streams across versions, and the floating-point arithmetic behind
the derived values can differ in the last bit between platforms and builds: on Windows some
`m_obs` values were observed to differ at about the 16th significant digit. The CSVs store
full precision, so such a regeneration gives different bytes and different `output_sha256`
values while being numerically equivalent. The stored files in `simulated/` remain the
reference dataset: elsewhere, regenerate with `--out-dir` outside `data/simulated/` and compare
numerically rather than by checksum. The checksums of the stored files and of their uncertainty
source (`processed/planet_sample.csv`) are unaffected and are checked exactly.

## Parameter-recovery experiments

**Status: initial trial and repeated campaign run on 2026-12-07.** The shared model
(`models.fit_model`, merged into `main` with PR #2) is connected to the generator. One initial fit
on the stored reference dataset ([Initial trial](#initial-trial)) and a repeated campaign of 90
fits ([Repeated campaign](#repeated-campaign)) were run, kept separate. The campaign's size and the
treatment of diagnostically flagged fits are **provisional**: not yet confirmed by the group.

The experiments test whether the model recovers α, γ and σ from data generated with known
values. They are controlled: the current generative choices are kept unchanged (log-uniform true
radii in 1–4 R⊕, Gaussian scatter in ln M, Gaussian errors in **linear** mass and radius, paired
uncertainties resampled from the real sample, no cut on observed radius, no clipping of negative
`m_obs`). They do **not** reproduce the full selection process of the real sample (see
[Synthetic data](#synthetic-data)).

### Initial trial

The existing reference dataset in `simulated/`: N = 42, α = ln 3, γ = 1.3, σ = 0.3, data seed
42, both error scales 1; proposed MCMC seed 2042. It checks model integration, sampling
diagnostics and execution time. On its own it does **not** establish reliable recovery.

This particular draw has low realised scatter: the true ln-mass residuals
ln M_true − α − γ ln R_true have standard deviation 0.22, not 0.3 (a draw this low or lower has
probability below 1 % for 42 planets). A posterior for σ centred below 0.3 is therefore expected
from this dataset and is not by itself evidence of model bias. The seed is kept as fixed in
advance; recovery is judged over the campaign, not this one dataset.

#### Running the initial trial

```bash
python scripts/08_parameter_recovery.py
```

About 10 s in total (fit 6 s) on the machine below. The script loads the observations, the
truth and the configuration separately and stops if the stored files do not match the SHA-256
values in `synthetic_config.json`. Only `m_obs`, `m_err`, `r_obs` and `r_err` reach the model
(`validation.model_input`). The true α, γ, σ are read from the configuration, and the truth file
is used only after the fit.

| setting | value |
|---|---|
| model | `models.fit_model`, model with intrinsic scatter, team priors unchanged (`models.PRIORS`) |
| model version | commit `fecfcab` (`main` after PR #10); `models.py` not modified locally |
| sampler | NUTS (PyMC 5.26.1), 4 chains × 1000 draws after 1000 tuning steps, `target_accept` = 0.95 (`models.TARGET_ACCEPT`, the team's current value) |
| seeds | data seed 42 (stored dataset), MCMC seed 2042 (fixed in this plan) |
| interval | equal-tailed 90 %: posterior quantiles 0.05 and 0.95, all chains pooled. The team's model checks (`scripts/05`) report 90 % HDIs instead |
| convergence criteria | the team's, from `diagnostics.py`: no divergences, R̂ < 1.01, bulk and tail ESS > 400, for α, γ, σ **and** all latent per-planet variables. Tree depth and BFMI are reported, not used as pass/fail criteria |
| environment | macOS 26.7.3 arm64, Python 3.12.16, NumPy 2.5.4, pandas 3.1.0, ArviZ 0.23.4 |

No departure from the team settings, and no retry: the first run passed every criterion.
Running the script again with the same settings gave an identical summary table.

Outputs:

| path | content |
|---|---|
| `results/recovery_initial_summary.csv` | one row per parameter: true value, posterior mean, median and sd, `q05`, `q95`, interval width, `contains_true`, median − true, R̂, bulk and tail ESS |
| `results/recovery_initial_run.json` | run record: SHA-256 of the three synthetic files and of the uncertainty source, data and MCMC seeds, true and realised parameters, true-radius distribution, priors, git commit and `models.py` hash and local-modification flag, sampler settings, criteria and diagnostics, run time, software versions |
| `results/figures/recovery_initial_posteriors.pdf` | posterior histograms of α, γ, σ with the 90 % interval shaded and the true value dashed |
| `results/traces/recovery_initial.nc` | full posterior (ArviZ netCDF); ignored by Git, regenerate with the command above |

#### Result of the initial trial

Diagnostics: 0 divergences; largest R̂ 1.005 (over all variables); smallest bulk ESS 1473
(σ) and tail ESS 1988; maximum tree depth 6 (limit 10, no draw at the limit); minimum BFMI
0.78. All team criteria are met, so the posterior can be interpreted.

| parameter | true | mean | median | sd | 90 % interval | width | contains true |
|---|---|---|---|---|---|---|---|
| α | 1.099 (ln 3) | 1.187 | 1.190 | 0.135 | [0.963, 1.403] | 0.439 | yes |
| γ | 1.300 | 1.153 | 1.151 | 0.137 | [0.931, 1.387] | 0.457 | yes |
| σ | 0.300 | 0.211 | 0.207 | 0.050 | [0.137, 0.298] | 0.161 | **no** (just above the upper end) |

Findings:

- The shared model runs on the synthetic observations without any change and samples cleanly.
- α and γ: the true values lie inside the 90 % intervals, 0.7 and 1.1 posterior sd from the
  medians. With 42 planets each is constrained to about ±0.14 (posterior sd).
- σ: the true 0.3 lies just outside the interval (upper end 0.298). This was anticipated
  above. The scatter actually drawn in this dataset is 0.221, and the posterior median (0.207)
  is close to it. A least-squares line through the true (ln R, ln M) of the 42 planets gives
  α = 1.213, γ = 1.132. The posterior medians lie close to these realised values, not the
  generating ones, which is consistent with sampling variation of this particular draw rather
  than with model bias.
- One fit cannot show whether the 90 % intervals cover the truth 90 % of the time; that needs
  the campaign.

The repeated campaign below looks at bias, precision and interval inclusion across datasets; this
single fit is kept as an example and is not part of the campaign's 90 fits.

### Repeated campaign

```bash
python scripts/10_recovery_campaign.py                  # all 90 fits, about 18 minutes; resumable
python scripts/10_recovery_campaign.py --replicates 1   # pilot: replicate j = 1 of each scenario
```

| scenario | `m_err_scale` | `r_err_scale` | replicates | data seed | MCMC seed |
|---|---|---|---|---|---|
| half errors | 0.5 | 0.5 | 30 | 1000 + j | 2000 + j |
| reference errors | 1 | 1 | 30 | 1000 + j | 2000 + j |
| double errors | 2 | 2 | 30 | 1000 + j | 2000 + j |

**Design.** j = 1, …, 30 indexes one synthetic dataset; the same j is used in all three scenarios.
Each dataset has N = 42 planets, α = ln 3, γ = 1.3, σ = 0.3 and true radii log-uniform in 1–4 R⊕,
and is generated in memory from its seed with the shared generator (no dataset is saved). The
scale factors multiply the reported `m_err`/`r_err` **and** the standard deviations of the noise
actually drawn. The scenarios are paired: for each j the true planets, the uncertainty-pair
sources and the standardised noise draws are identical across scenarios (largest difference of
the standardised residuals 2.3·10⁻¹⁴, checked before the run for all 30 replicates and kept under
test). So there are **30 independent datasets per scenario**, each seen at three noise levels,
not 90 independent datasets within one condition.

**Fit.** Shared model with intrinsic scatter (`models.fit_model`), team priors unchanged; only
`m_obs`, `m_err`, `r_obs`, `r_err` are passed (`validation.model_input`); truth is used only for
the comparison. NUTS, 4 chains × 1000 draws after 1000 tuning steps, `target_accept` = 0.95, as in
the initial trial; one fit at a time. The prior on the latent radii, ln R ~ Normal(ln 2, 0.5),
differs mildly from the generator's log-uniform radii (see [Synthetic data](#synthetic-data)).

**Fixed before the first fit** (stored in `campaign_config.json`): point estimator = posterior
mean (the median is recorded too); interval = equal-tailed 90 % (posterior quantiles 0.05 and 0.95,
chains pooled); primary diagnostic criteria = the team's (`diagnostics.py`): no divergences,
R̂ < 1.01, bulk and tail ESS > 400 for α, γ, σ and all latent per-planet variables; tree depth at
the limit and BFMI < 0.3 recorded as secondary flags; summary methods as below; retry policy:
none, every first attempt is kept.

**Execution (2026-12-07).** All 90 fits completed (no numerical failure); about 18 minutes of
sampling in total (1061 s; 9–15 s per fit on average, depending on the scenario). 30 fits completed
per scenario; 86 meet all primary criteria (half 28, reference 29, double 29). The other 4 fail one
criterion each and are kept and reported: three exceed the R̂ threshold and one has one divergence.
R̂ is compared unrounded with `r_hat < 1.01` (`diagnostics.check_convergence`).

| fit | failed criterion | value | other diagnostics |
|---|---|---|---|
| half, j = 8 | R̂ < 1.01 | 1.015 (`z[4]`; γ: 1.014) | 0 divergences, min ESS 622 |
| half, j = 27 | R̂ < 1.01 | 1.013 (`z[17]`) | 0 divergences, min ESS 968 |
| reference, j = 8 | R̂ < 1.01 | 1.01005 (`ln_mass_latent[34]`; 1.0100 when rounded to 4 decimals) | 0 divergences, min ESS 1374 |
| double, j = 15 | no divergences | 1 divergence | max R̂ 1.005, min ESS 1136 |

No draw reached the maximum tree depth and the smallest BFMI was above 0.3 in every fit. The four
flags were not investigated beyond locating the worst variable; sampling problems in these fits are
not ruled out. Following the policy fixed before the run, no fit was re-run, replaced or
reclassified, and the thresholds were not changed. (Whether a flagged fit's intervals contain the
true values says nothing about its diagnostics; those intervals are in `fits.csv`.)

**Results.** Main numbers use the diagnostically acceptable subset: the 86 fits that meet all primary
criteria, n = 28 / 29 / 29 for half / reference / double. The same summaries for all 90 completed
fits (n = 30 per scenario) are in `summary_completed.csv` and shown next to them in the backup
figures. Filtering on diagnostics can change aggregate estimates; the side-by-side comparison checks
this sensitivity. Here the two differ by at most 0.015 in mean error and 0.005 in mean width;
inclusion counts for both are in the last two columns.

| parameter | scenario | n | mean error ± SE | RMSE | mean 90 % width | inclusion k/n (95 % Wilson) | all completed k/30 |
|---|---|---|---|---|---|---|---|
| α | ×0.5 | 28 | −0.004 ± 0.024 | 0.124 | 0.425 | 27/28 (0.82–0.99) | 29/30 |
| α | ×1 | 29 | −0.027 ± 0.030 | 0.159 | 0.561 | 28/29 (0.83–0.99) | 29/30 |
| α | ×2 | 29 | −0.070 ± 0.038 | 0.211 | 0.776 | 29/29 (0.88–1.00) | 30/30 |
| γ | ×0.5 | 28 | −0.004 ± 0.023 | 0.119 | 0.486 | 27/28 (0.82–0.99) | 29/30 |
| γ | ×1 | 29 | +0.017 ± 0.030 | 0.160 | 0.613 | 27/29 (0.78–0.98) | 28/30 |
| γ | ×2 | 29 | +0.063 ± 0.034 | 0.192 | 0.819 | 29/29 (0.88–1.00) | 30/30 |
| σ | ×0.5 | 28 | +0.004 ± 0.007 | 0.037 | 0.159 | 28/28 (0.88–1.00) | 30/30 |
| σ | ×1 | 29 | +0.016 ± 0.010 | 0.057 | 0.220 | 26/29 (0.74–0.96) | 27/30 |
| σ | ×2 | 29 | +0.003 ± 0.019 | 0.101 | 0.344 | 25/29 (0.69–0.95) | 26/30 |

Error = posterior mean − true value. Monte Carlo (finite-replicate) uncertainty: SE = sd/√n for
the mean error and the mean width; delta method for the RMSE (`se_rmse` in the CSVs); binomial SE
and 95 % Wilson interval for inclusion. Paired comparisons with the reference scenario
(`paired_differences.csv`, 30 pairs) show the 90 % interval of α narrowing by 0.134 ± 0.007 with
half errors and widening by 0.217 ± 0.014 with double errors; γ and σ behave alike.

**Reading.** All nine mean errors lie within 2 SE of zero (largest |error|/SE = 1.9, α and γ with
double errors, in opposite directions, consistent with their posterior correlation): **no clearly
detected bias at this parameter setting**. Precision degrades with the measurement uncertainty, and
the reported interval widths grow accordingly. Empirical inclusion ranges from 25/29 to 100 %,
with denominators of 28 or 29 for acceptable fits, and from 26/30 to 30/30 for all completed fits;
every Wilson interval contains 0.90, so the rates are consistent with 90 % but measured
imprecisely. The
realised scatter of the 30 datasets has median 0.285 (range 0.243–0.344); the initial dataset's
0.22 was unusually low.

**Figures** (script 09, from the saved summaries; no traces needed):
`python scripts/09_presentation_figures.py --only campaign` writes
`results/figures/recovery_campaign_errors.pdf` (mean error ± 1.96 SE, acceptable fits),
`recovery_campaign_inclusion.pdf` and `recovery_campaign_widths.pdf` (acceptable and all completed
fits side by side). A figure of the individual replicate intervals was considered in the plan but
not made; the per-fit intervals are in `fits.csv`.

**Outputs** (`results/recovery_campaign/`): `campaign_config.json` (design and pre-specified
methods), `fits/<fit_id>.json` (one record per attempted fit, written as it completes; a record is
reused only if its fingerprint of inputs and settings matches), `fits.csv` (one row per fit and
parameter), `summary_completed.csv`, `summary_acceptable.csv`, `paired_differences.csv` and
`run.json` (command, git commit, SHA-256 and uncommitted-change flag of each relevant source file,
input hash, software versions, counts, run time). Traces: `results/traces/recovery_campaign/`
(ignored by Git; recreated by rerunning script 10 after moving the records away).

### Recorded quantities

Per fit and parameter (`fits.csv`, `fits/*.json`): scenario, replicate, data and MCMC seed, error
scale, true value; posterior mean, median, sd, 0.05 and 0.95 quantiles, width, whether the
interval contains the true value, median − true; parameter R̂, bulk and tail ESS; fit-level
divergences, largest R̂ and smallest bulk/tail ESS over all variables, maximum tree depth, draws at
the limit, smallest BFMI, pass/fail of each criterion; status, error message (if any), elapsed
time; realised scatter and least-squares α, γ of the dataset's true values.

Per scenario and parameter (`summary_*.csv`): planned, attempted, completed and acceptable fits;
n used; mean signed error of the posterior mean with SE; RMSE with SE; mean width with SE; k, k/n,
binomial SE and Wilson interval. The earlier draft of this plan used the posterior median for the
error summaries; the campaign uses the posterior mean, as specified before the run, and records the
median as well. Failed fits would be counted as attempted and never as interval misses; none
occurred.

### Interpretation limits

- 30 datasets per scenario give an initial assessment only; inclusion rates are estimated with
  limited precision (binomial standard error about 5.5 percentage points at 90 % with n = 30).
- 90 % posterior intervals are not guaranteed to have 90 % frequentist coverage at every fixed
  true parameter value; the campaign measures coverage at one parameter point.
- This is a recovery study at fixed true parameters. It is distinct from simulation-based
  calibration, which draws the parameters from the prior.
- One generating setting (α = ln 3, γ = 1.3, σ = 0.3, N = 42) only; no statement about other
  parameter values, sample sizes or radius ranges.
- The generator's log-uniform true radii differ from the model's prior on latent radii, and the
  simulation applies no observational selection, unlike the real sample.
- The use of the 86 acceptable fits for the main numbers is provisional; all 90 are reported.
  Diagnostic filtering can change aggregate estimates; the side-by-side summaries show by how much.

## Work package 1: scope and progress

Work package 1 covers real-data preparation, synthetic-data generation and parameter recovery
with the shared model, plus the shared usability and communication tasks. Every requirement has
its own row below. This section is maintained by hand: statuses, counts and the publication
status are as written on **2026-12-07** and do not update automatically.

| status | meaning |
|---|---|
| COMPLETE | implemented; the stated outputs exist and the stated checks were performed |
| PARTIAL | part is implemented or verified; the rest is listed as remaining |
| PLANNED | designed and documented, not executed |
| BLOCKED | cannot be executed until a dependency exists |
| DEFERRED | deliberately postponed |
| NOT VERIFIED | a check that is possible but has not been performed |

"Automated" checks run with `python -m pytest tests` (see [Reproducing](#reproducing)).
"One-off" checks were performed once on the stated date and are not repeated by the tests.
Implemented code whose use by the shared model has not been tried is **not** counted as
executed model integration.

### A. Real-data preparation

| ID | requirement | status | implemented or completed | supporting file, function or verification | remaining action, dependency or decision |
|---|---|---|---|---|---|
| D01 | Obtain the Wolfgang, Rogers & Ford (2016) source catalogue, documentation and measurement references | COMPLETE (arXiv route) | Table 2 of the accepted manuscript, arXiv **1504.07557v2**, member `MRpdf_accepted.tex`; table notes read from the same TeX; per-row author-year references kept | `data/raw/arxiv_wolfgang2016/`; [Source and provenance](#source-and-provenance); one-off: archive downloaded, hash matched and extraction reproduced on 2026-11-02 and 2026-11-03; CDS/VizieR comparison reported by Theo Mommsen in his pull-request review (same 42 planets and measurements; `--source cds` gives the same sample and 90 audit decisions) | Corrected CDS reference reader not yet run on the real `refs.dat` locally; comparison with the published ApJ table: NOT VERIFIED. The full arXiv archive is not stored, only its hash |
| D02 | Preserve source inputs without modifying their scientific contents | COMPLETE | The four delivered raw files are unchanged; `SOURCE.json` records their hashes. Three derived same-source snapshots were omitted on 2026-11-04 (not source data) | `verify_arxiv_package` on every run of script 01; automated: `test_reduced_arxiv_package_verifies_without_omitted_files`, `test_arxiv_package_rejects_missing_required_file`, `test_arxiv_package_rejects_changed_required_file`, `test_arxiv_package_omissions_are_not_a_general_exemption`, `test_arxiv_package_rejects_malformed_source_record` | `SOURCE.json` has no hash of its own (structure checked only) |
| D03 | Identify the baseline sample with radial-velocity masses | COMPLETE | Note code 0 marks the RV baseline (definition read from the TeX table notes); 62 of 90 rows | `select_sample`; automated: `test_every_row_decision_reconciles_with_tex_and_rules` and the fixture tests | – |
| D04 | Apply the inclusive observed-radius criterion 1 ≤ r_obs ≤ 4 R⊕ | COMPLETE | Cut on `r_obs` only, both ends included; uncertainties are not used. 51 baseline rows in range. Kepler-68 c (r_obs = 1.00) included; Kepler-4 b (4.00) excluded as non-baseline; Kepler-106 d (0.95 ± 0.13) excluded | `RADIUS_MIN`, `RADIUS_MAX` in `data.py`; automated: `test_real_negative_masses_and_boundaries` and edge fixtures | – |
| D05 | Extract planet names, observed masses and radii, and their uncertainties | COMPLETE | All 90 rows parsed in original order; `---` in the source becomes missing, never 0 | `read_arxiv_table2`; automated: `test_extracted_table_matches_tex_excerpt` (every value against the TeX excerpt) | – |
| D06 | Preserve catalogue notes and measurement references | COMPLETE | `note_raw`, `note_codes`, `ref_1`, `ref_mr` for every row. These are the table's author-year citations (e.g. `Marcy(2014)`), not expanded bibliography entries; `ref_1_text`, `ref_mr_text` are empty on the arXiv route | automated: `test_selected_rows_carry_source_values_notes_and_references`, `test_every_row_decision_reconciles_with_tex_and_rules` | Expanded bibliography text is not included; it is not needed for modelling |
| D07 | Verify units and provide a consistent table | COMPLETE | M⊕ and R⊕ throughout, as in the Table 2 header; one symmetric 1σ uncertainty per quantity | [Measurement uncertainties](#measurement-uncertainties); one-off: Table 2 header and the paper's measurement model read in the TeX on 2026-11-03 | The VizieR metadata page was read online but no copy is stored |
| D08 | Check missing/nonfinite values, invalid uncertainties and duplicate identities | COMPLETE | Selection rules 1, 5, 6 and 7; `load_sample` re-validates on loading. The source has no duplicate names, and no selected value is missing | `validate_sample`, `load_sample`; automated: fixtures `FAKE-011`–`FAKE-014`, `test_duplicate_names_flagged_unresolved`, `test_validate_sample_rejects_violations` | – |
| D09 | Retain negative observed masses with valid uncertainties | COMPLETE | Kepler-100 d (−4.36 ± 4.10 M⊕) and Kepler-113 c (−4.60 ± 6.20 M⊕) kept unchanged; no clipping, no logarithm of `m_obs` | automated: `test_real_negative_masses_and_boundaries`, `test_negative_and_zero_masses_retained_unchanged` | – |
| D10 | Identify and exclude upper-limit-only entries | COMPLETE | Notes 4–6 excluded: 9 baseline rows in the radius range (7 note 4, 1 note 5, 1 note 6). In all 14 rows with these notes the paper prints `---` for the mass and the bound sits in the σ_Mobs column; the audit keeps the bound unchanged and never treats it as a 1σ error | `UPPER_LIMIT_NOTE_MEANING`, `UPPER_LIMIT_POLICY`; automated: `test_upper_limit_rows_have_bounds_only`, `test_upper_limit_notes_excluded_with_original_values_kept` | – |
| D11 | Document every source row's inclusion/exclusion decision and reason | COMPLETE | `selection_audit.csv`: 90 rows, each with status and the first failing rule in the documented order | automated: `test_every_row_decision_reconciles_with_tex_and_rules` | – |
| D12 | Verify the expected 42-planet selection and explain any discrepancy | COMPLETE | 90 → 62 (baseline) → 51 (radius) → 42 after removing 9 upper-limit rows. The rules were not tuned to reach 42; there is no discrepancy | generated [Sample summary](#sample-summary-generated); automated: `test_stage_counts_from_tex_match_summary` | – |
| D13 | Produce the observed mass–radius figure with error bars | COMPLETE | `results/figures/mass_radius_observed.pdf` (see [figure entry](#processed-real-data-and-figure)) | `plot_mass_radius`; automated: `test_plot_places_points_at_measured_coordinates` (fixtures); one-off 2026-11-03: all 42 points and error-bar ends of the real figure checked, PDF rendered and inspected; byte-identical regeneration checked 2026-11-04 | Styling for the report: deferred with the report (U06) |
| D14 | Describe sample size, measurement ranges, uncertainty quality and noteworthy cases | COMPLETE | Generated summary: stage counts, ranges, median uncertainties, negative masses, boundary rows, exclusions by reason | `summarise`, script 01 `render_summary`; automated: summary block idempotence (`test_script_end_to_end_on_fixtures`); one-off independent recomputation 2026-11-03 | – |
| D15 | Provide the agreed CSV interface for work package 2 | COMPLETE (format and local contract) | CSV accepted as the exchange format. Measurement columns `m_obs`, `m_err`, `r_obs`, `r_err` in linear M⊕/R⊕, plus identifiers, notes and references; `load_sample` returns a validated DataFrame | [Using the sample](#using-the-sample); automated: `test_processed_files_match_fresh_selection` | – (used by the shared model through `load_sample` in scripts 03–06; merged into `main` with PR #1) |

**Outputs of A:** `data/processed/planet_sample.csv`, `data/processed/selection_audit.csv`,
`results/figures/mass_radius_observed.pdf` and the generated summary block in this file, all
produced by `python scripts/01_prepare_observational_data.py`. Source integrity (hashes),
selection validation (against the same TeX source) and external catalogue comparison (not
performed) are separate things; see [Source and provenance](#source-and-provenance).

### B. Synthetic-data generation

| ID | requirement | status | implemented or completed | supporting file, function or verification | remaining action, dependency or decision |
|---|---|---|---|---|---|
| S01 | Reusable generator consistent with the proposed relation, intrinsic scatter in log mass | COMPLETE | `simulate(config, error_pairs)` returns observations and truth | `simulation.py`; automated: `test_generative_distributions_large_sample`; one-off 2026-11-03: an independent reimplementation of the documented draw order reproduced the reference files (differences ≤ 2·10⁻¹⁵) | – |
| S02 | Choose, configure and record true α, γ, σ | COMPLETE | Reference α = ln 3, γ = 1.3, σ = 0.3: illustrative choices, not fitted values | `SimulationConfig`; `parameters` in `synthetic_config.json`; automated: `test_reference_defaults` | – |
| S03 | Define and document the true-radius distribution | COMPLETE | Log-uniform between `r_min` = 1 and `r_max` = 4 R⊕ | [Generative model](#generative-model); `true_radius_distribution` in the config; automated: large-sample KS test | – |
| S04 | True masses from ln(M_true/M⊕) = α + γ ln(R_true/R⊕) + ε, ε ~ Normal(0, σ²) | COMPLETE | Natural logarithms; true masses and radii always > 0; σ = 0 gives the exact power law | automated: `test_generative_distributions_large_sample` (200,000 planets, fixed seed), `test_zero_scatter_follows_power_law_exactly` | – |
| S05 | Plausible heterogeneous uncertainties from the real sample | COMPLETE | (m_err, r_err) pairs of the 42 real planets resampled together, with replacement; source file hash and the source row per planet recorded | `empirical_error_pairs`; `error_source_row` in the truth file; automated: `test_error_pairs_preserved_and_scaled` | Assumes uncertainties independent of the true mass and radius (see [Synthetic data](#synthetic-data)) |
| S06 | Gaussian measurement noise in linear mass and radius | COMPLETE | m_obs ~ N(M_true, m_err²), r_obs ~ N(R_true, r_err²); negative `m_obs` kept (2 in the reference dataset); no cut on `r_obs` (1 outside 1–4 R⊕) | automated: large-sample standardised-residual checks, `test_negative_observed_masses_retained`, `test_shapes_alignment_and_positivity` | – |
| S07 | Store true quantities separately from simulated observations | COMPLETE | Separate observations and truth files; `load_synthetic_observations` reads neither the truth nor the configuration | automated: `test_observation_loader_hides_truth` | – |
| S08 | Record seeds and reproducibility information | COMPLETE (current environment) | Seed, `numpy.random.default_rng` (PCG64), draw order, Python/NumPy/pandas versions and output hashes recorded; no timestamps | `synthetic_config.json`; automated: `test_script_reproducible_bytes`, `test_reproducible_and_seed_dependent` | Identical output across NumPy versions: NOT VERIFIED, not guaranteed by NumPy. Across platforms: not byte-identical (Windows differs at about the 16th significant digit of some `m_obs`) |
| S09 | Allow changes to sample size, true parameters and uncertainty levels | COMPLETE | `SimulationConfig` and script options for N, α, γ, σ, seed, radius bounds and error scales; invalid values rejected | automated: `test_invalid_configuration_rejected`, `test_script_rejects_invalid_configuration` | – |
| S10 | Scientific reference dataset comparable in size to the real sample | COMPLETE | `data/simulated/`: 42 planets, reference configuration. Its realised scatter is low (0.22 instead of 0.3; see [Initial trial](#initial-trial)) | automated: `test_stored_reference_dataset_matches_configuration` | – |
| S11 | Synthetic measurement columns and units compatible with the real-data interface | COMPLETE (columns) | Same names and units for `m_obs`, `m_err`, `r_obs`, `r_err`. The full schemas differ: `sim_id` replaces `source_row`, and there are no notes or references | `OBS_COLUMNS` in `simulation.py` | – (fitted by the shared model in the initial recovery trial, R01) |

Key points (details in [Synthetic data](#synthetic-data)):

- **Scatter versus uncertainty:** σ is the spread of the true ln M around the relation; `m_err`
  and `r_err` are measurement noise in linear units.
- **Mean and median:** α + γ ln R is the conditional **mean of ln M**; exp(α) R^γ is therefore the
  conditional **median** of M; the conditional **mean** of M is exp(α + σ²/2) R^γ.
- **Controlled experiment:** true radii are bounded by construction and there is no
  observed-radius selection, so the full selection of the real sample is not reproduced.
- **Truth is never an input to fitting:** give the model only the observations file.
- **Fixtures versus simulation:** `FAKE-…` values in the tests are small technical fixtures;
  `data/simulated/` is the scientific reference dataset.
- **What completes generation:** the reusable generator plus the reference draw. Repeated
  Bayesian fitting belongs to recovery (C).

### C. Parameter recovery

The initial trial (one fit, seed 42) and the repeated campaign (90 fits) were run on 2026-12-07;
see [Parameter-recovery experiments](#parameter-recovery-experiments). Campaign size and the
treatment of flagged fits are provisional until confirmed by the group.

| ID | requirement | status | implemented or completed | supporting file, function or verification | remaining action, dependency or decision |
|---|---|---|---|---|---|
| R01 | Connect the generator to the shared Bayesian model | COMPLETE | The synthetic observations are fitted with the unchanged `models.fit_model`; model and generator agree on natural logarithms, Earth units, scatter in ln M, linear Gaussian measurement errors and the meaning of α, γ, σ; latent-radius prior mismatch documented under [Synthetic data](#synthetic-data) | `scripts/08_parameter_recovery.py`, `scripts/10_recovery_campaign.py`, `validation.model_input` | – |
| R02 | Pass only simulated observations and uncertainties; keep truth separate | COMPLETE | Only `m_obs`, `m_err`, `r_obs`, `r_err` reach the model; truth columns refused; truth used only after the fit | `validation.model_input`, `validation.run_campaign`; automated: `test_model_input_keeps_only_measurements`, `test_run_campaign_resumes_records_failures_and_refuses_other_configs`, `test_observation_loader_hides_truth` | – |
| R03 | Run the model on simulated datasets | COMPLETE | Initial trial (1 fit) and campaign (90 fits, all completed) | `results/recovery_initial_run.json`, `results/recovery_campaign/run.json` | – |
| R04 | Obtain posteriors for α, γ, σ | COMPLETE | Posteriors of all 91 fits saved as traces; summaries in the CSVs | `results/traces/` (not committed), `results/recovery_campaign/fits.csv` | – |
| R05 | Compare posterior estimates with generating truth | COMPLETE | Mean signed error and RMSE of the posterior mean per scenario and parameter, with Monte Carlo SE | `validation.summarize_campaign`; `summary_acceptable.csv`, `summary_completed.csv`; automated: `test_summarize_campaign_counts_and_formulas` | – |
| R06 | Examine credible intervals and estimation precision | COMPLETE | Equal-tailed 90 % intervals: mean width and inclusion k/n with Wilson intervals; paired width differences between scenarios | `summary_*.csv`, `paired_differences.csv`; automated: `test_paired_differences_use_replicates_completed_in_both` | – |
| R07 | Repeat recovery across realisations, with an agreed manageable campaign size | COMPLETE (size provisional) | 3 scenarios × 30 paired datasets, seeds 1000 + j / 2000 + j; resumable runner with per-fit records | [Repeated campaign](#repeated-campaign); `validation.campaign_plan`, `run_campaign`; automated: `test_campaign_plan_seeds_and_ids`, `test_campaign_scenarios_are_paired` | Group confirmation of 30 replicates per scenario |
| R08 | Assess informativeness at about 42 planets | COMPLETE | RMSE and interval widths at N = 42 for three noise levels | [Repeated campaign](#repeated-campaign) | – |
| R09 | Examine reduced and increased measurement uncertainties | COMPLETE | Error scales 0.5, 1 and 2, paired by dataset; widths and RMSE grow with the scale | `paired_differences.csv`; `recovery_campaign_widths.pdf` | – |
| R10 | Tables and figures comparing truth, estimates and uncertainty | COMPLETE | Detailed and summary tables; figures of mean error, inclusion and width; initial-trial table and posterior figure | `results/recovery_campaign/`, `results/figures/recovery_campaign_*.pdf`, `recovery_initial_*`; `plotting.plot_campaign_*`; automated: `test_campaign_figures_plot_the_summary_values` | Individual replicate-interval figure not made (data in `fits.csv`) |
| R11 | Explain which parameters are recovered well or weakly constrained | COMPLETE | No clearly detected bias at this setting; precision degrades with noise; limits stated | [Repeated campaign](#repeated-campaign), [Interpretation limits](#interpretation-limits) | – |
| R12 | Coordinate sampling problems with work packages 2 and 4 before interpreting | PARTIAL | Team settings and criteria applied; the 4 diagnostic flags (3 × R̂ ≥ 1.01, 1 divergence) reported, all fits kept, main numbers from the 86 acceptable fits with all 90 completed fits shown | `fits/*.json`; [Repeated campaign](#repeated-campaign) | Group agreement on the treatment of flagged fits |

### D. Group usability and communication

| ID | requirement | status | implemented or completed | supporting file, function or verification | remaining action, dependency or decision |
|---|---|---|---|---|---|
| U01 | Reusable functionality in shared package modules | COMPLETE | `data.py`, `plotting.py`, `simulation.py`; scripts and notebook import them instead of copying code | [Reusable modules](#reusable-modules) | – |
| U02 | Exploration in the personal notebook | COMPLETE | `notebooks/01_mariasole_data_exploration.ipynb`, using shared functions only; outputs not stored | one-off: executed in a fresh kernel on 2026-11-04 | – |
| U03 | Scripts reproducing the existing final tables and figures | COMPLETE | Scripts 01 and 02 regenerate every current output byte for byte (script 02: in the recorded environment; other platforms can differ in the last floating-point digit, see [Regenerating and loading](#regenerating-and-loading)) | automated: `test_script_end_to_end_on_fixtures`, `test_script_reproducible_bytes`, `test_processed_files_match_fresh_selection`; one-off 2026-11-04: both scripts run twice in an isolated copy | Script 08 gave an identical summary when rerun; script 10 is resumable and seeded, but a full bitwise rerun of the campaign was not performed; script 09 regenerates the campaign figures from the saved summaries |
| U04 | Document environment, dependencies, seeds and execution commands | PARTIAL | `environment.yml` (pytest added for WP1); commands in [Reproducing](#reproducing) and [Regenerating and loading](#regenerating-and-loading); seeds documented | Checked in the existing shared environment | Setup of a clean environment from `environment.yml`: NOT VERIFIED. If bare `python` does not resolve to the environment's interpreter (e.g. pyenv shims ahead of conda on `PATH`), call that interpreter by its full path |
| U05 | Prepare and share datasets and interfaces with the model and cross-validation developers | COMPLETE | Files and loaders merged into `main` with PR #1. Real sample used by the team's scripts 03–06 through `load_sample`; synthetic observations fitted by the shared model in script 08 | `scripts/03`–`06`, `scripts/08_parameter_recovery.py` | Share the recovery work (this branch) with the group |
| U06 | Report contribution on data, simulations and recovery | DEFERRED | Not started, by decision | – | Recovery results now exist |
| U07 | Prepare and present the results | PARTIAL | Five slides and backup slides M1–M6 for the presentation of 9 December 2026, with their figures | [`presentation/`](../presentation/README.md); script 09 | Rehearsal and presentation |
| U08 | Overall report revision and individual contribution statement | DEFERRED | Not started, by decision | – | – |

### Remaining work

- **Can still be done independently:** run the corrected CDS reference reader on the real
  `refs.dat` (`--source cds`); compare with the published ApJ table; set up a clean environment
  from `environment.yml` and run the tests.
- **Decisions to agree with the group:** confirm the campaign size (30 datasets per scenario) and
  the use of the 86 acceptable fits for the main numbers (all 90 are reported); whether the
  diagnostic criteria should also include tree depth and BFMI (Eleni's slide lists them; all
  campaign fits pass them anyway).
- **Possible extensions (not started):** more replicates per scenario (e.g. 300), other generating
  settings or sample sizes, simulated observational selection, simulation-based calibration.
- **Deferred:** report section and contribution statement (U06, U08).
- **Publication:** review and merge of the feature branch into `main` with the group.

## File inventory and purpose

Every file added or modified for work package 1 that currently exists, relative to the
repository root. The counts are maintained by hand (as of 2026-11-04).

The **WP1 contribution** column records what work package 1 did in this repository: *Added for
WP1* (the file did not exist in the team's initial repository; this includes files already
committed locally for WP1) or *Existing team file extended for WP1* (a file of the team's initial
repository that WP1 changed). It describes the repository contribution only, not authorship of
the scientific content: the source catalogue and its measurements are by Wolfgang, Rogers &
Ford (2016) and the measurement references preserved in the catalogue (`ref_1`, `ref_mr`).
Mariasole Agazzi is responsible for the WP1 data preparation, simulations and associated
implementation.

### Source material, extraction and provenance

All in `data/raw/arxiv_wolfgang2016/`, all new, never edited. Roles and hash coverage are
described under [Source and provenance](#source-and-provenance).

| path | WP1 contribution | contents | producer → consumer | retained for |
|---|---|---|---|---|
| `table2_original_rows.tex` | Added for WP1 | **Original source excerpt:** the 90 data rows of Table 2 exactly as typeset (`&`-separated fields, `\phantom` padding, `---` for missing values). The table header, caption, notes, bibliography and the rest of the paper are **not** included | `extract_table2.py` → `tests/test_real_data.py` (independent reconciliation) | verification |
| `table2_arxiv_all_rows.json` | Added for WP1 | **Extracted representation** of the same rows. Top-level keys: `schema_version` (1), `source` (arXiv URL), `units` (day, Earth mass, Earth radius), `column_notes`, `rows` (90 objects with `source_row`, `name`, `period_days`, `m_obs`, `m_err`, `r_obs`, `r_err`, `first_reference`, `mass_radius_reference`, `note_text`, `note_codes`; `null` = `---`) | `extract_table2.py` → `read_arxiv_table2` (script 01) | reproduction (pipeline input) |
| `extract_table2.py` | Added for WP1 | Standard-library script: downloads the arXiv archive, checks its hash, extracts the rows from `MRpdf_accepted.tex`, writes the full original output (including the three omitted snapshots) | run by hand → [Reproducing](#reproducing) | reproduction of the extraction |
| `SOURCE.json` | Added for WP1 | Provenance record. Keys: `paper`, `doi`, `arxiv_version`, `source_url`, `paper_url`, `access_date`, `source_archive_sha256`, `source_member`, `source_member_sha256`, `extraction_script_sha256`, `method`, `source_archive_included_in_handover`, `cds_files_downloaded` (false), `not_cds_original_files`, `output_sha256` (hashes of the five extraction outputs) | `extract_table2.py` → `verify_arxiv_package` | provenance, integrity |

### Processed real data and figure

All new; produced by script 01.

| path | WP1 contribution | contents | consumer | retained for |
|---|---|---|---|---|
| `data/processed/planet_sample.csv` | Added for WP1 | **Fitting sample:** 42 data rows, 12 columns, original table order; schema under [Using the sample](#using-the-sample). No missing measurements; `ref_1_text` and `ref_mr_text` are empty in every row | `load_sample` → work packages 2–4, notebook, script 02 (uncertainty pairs), tests | scientific output |
| `data/processed/selection_audit.csv` | Added for WP1 | **Every source row:** 90 data rows (42 included, 48 excluded, 0 unresolved), columns listed below | notebook, `load_sample` (warns on unresolved rows), people checking the selection | documentation, verification |
| `results/figures/mass_radius_observed.pdf` | Added for WP1 | The 42 selected planets: observed radius (x, R⊕) against observed mass (y, M⊕), ±1σ error bars in both directions, linear axes. Masses > 0 as blue circles, masses ≤ 0 as orange squares (2), dashed line at M = 0. Fixed PDF creation date, so it regenerates identically | report, presentation | scientific output |

`selection_audit.csv` columns: `source_row`, `name`, `m_obs`, `m_err`, `r_obs`, `r_err`,
`note_raw`, `note_codes`, `ref_1`, `ref_mr` (as in the sample); `status` (included / excluded /
unresolved); `reason` (first failing rule, empty for included rows); `period` (orbital period,
days); `mass_upper_bound_note` (True for the 14 rows flagged by notes 4–6). Missing values are
empty cells: `m_obs` in exactly those 14 rows, where the paper prints `---` and `m_err` holds the
upper bound; `note_raw`/`note_codes` in the 9 rows with a blank note (all non-baseline).

### Synthetic observations, truth and configuration

All new in `data/simulated/`; produced by script 02 from the reference configuration. Synthetic,
**not** observations.

| path | WP1 contribution | contents | consumer | retained for |
|---|---|---|---|---|
| `synthetic_observations.csv` | Added for WP1 | 42 data rows: `sim_id` (1–42), `name` (`SIM-001`…), `m_obs`, `m_err` (M⊕), `r_obs`, `r_err` (R⊕); same meanings and units as the real measurement columns; no missing values; `m_obs` can be negative | `load_synthetic_observations` → future recovery fits | recovery input |
| `synthetic_truth.csv` | Added for WP1 | 42 data rows: `sim_id`, `name`, `m_true` (M⊕, > 0), `r_true` (R⊕, > 0), `error_source_row` (real `source_row` whose uncertainty pair was used); no missing values | `load_synthetic_truth` → future comparison with posteriors | recovery truth |
| `synthetic_config.json` | Added for WP1 | Keys: `description`, `files`, `model` (equations, median and mean mass formulas), `parameters` (α, γ, σ), `n_planets`, `seed`, `true_radius_distribution` (type, bounds), `measurement_uncertainties` (source file and SHA-256, number of pairs, method, both scale factors), `selection` ("none"), `rng` (generator, bit generator, draw order), `software` (Python, NumPy, pandas versions), `output_sha256` | `load_synthetic_config`, `config_from_record` → tests, future recovery | reproduction, provenance |

### Recovery outputs

The initial trial is produced by script 08 (see [Running the initial trial](#running-the-initial-trial)),
the campaign by script 10 (see [Repeated campaign](#repeated-campaign)).

| path | WP1 contribution | contents | use |
|---|---|---|---|
| `results/recovery_initial_summary.csv` | Added for WP1 | 3 rows (α, γ, σ): `parameter`, `true`, `mean`, `median`, `sd`, `q05`, `q95`, `width`, `contains_true`, `median_minus_true`, `r_hat`, `ess_bulk`, `ess_tail`; rounded to 4 decimals | result table of the initial trial |
| `results/recovery_initial_run.json` | Added for WP1 | Run record: data hashes and seeds, true and realised parameters, priors, model commit and `models.py` hash, sampler settings, diagnostics, run time, software versions | provenance |
| `results/figures/recovery_initial_posteriors.pdf` | Added for WP1 | Posterior histograms of α, γ, σ, 90 % interval shaded, true value dashed | report and presentation |
| `results/recovery_campaign/campaign_config.json` | Added for WP1 | Design, seed mapping, generator, priors, sampling, estimators, interval, diagnostic criteria, summary methods, retry policy; the list of the 90 planned fits | written before the first fit; checked on every rerun |
| `results/recovery_campaign/fits/` | Added for WP1 | 90 JSON records, one per attempted fit (`<scenario>_j<NN>.json`): identifiers, seeds, fingerprint, per-parameter summary, diagnostics, status, elapsed time, realised parameters | resumable execution record |
| `results/recovery_campaign/fits.csv` | Added for WP1 | 270 rows (fit × parameter) with all per-fit quantities | detailed table |
| `results/recovery_campaign/summary_completed.csv`, `summary_acceptable.csv` | Added for WP1 | 9 rows each (scenario × parameter): counts, mean error, RMSE, width, inclusion, with Monte Carlo SE and Wilson interval | summary tables |
| `results/recovery_campaign/paired_differences.csv` | Added for WP1 | Paired differences of the absolute error and the width, half and double versus reference | scenario comparison |
| `results/recovery_campaign/run.json` | Added for WP1 | Command, git commit, source hashes and change flags, input hash, software, counts, run time | provenance |

The posterior traces `results/traces/recovery_initial.nc` and `results/traces/recovery_campaign/*.nc`
are regenerated by scripts 08 and 10 and ignored by Git (`results/traces/*`, `*.nc`); they are not
counted below.

### Presentation figures

Slide versions for the group presentation, made by script 09 from saved results only: no
fitting, so they match the recorded numbers exactly. `--only campaign` makes the three campaign
figures from the summary CSVs alone (no traces needed). Same style as the team's slide figures
(font size 11, team colours, no figure titles). The slide sources are in
[`presentation/`](../presentation/README.md).

| path | WP1 contribution | contents | use |
|---|---|---|---|
| `results/figures/mass_radius_observed_slide.pdf` | Added for WP1 | Same content as `mass_radius_observed.pdf` (all 42 planets, ±1σ in both directions, linear axes, negative masses at their measured values), smaller and without a title | slide 1 |
| `results/figures/synthetic_reference_data.pdf` | Added for WP1 | Left: true planets, the generating median exp(α) R^γ and the central 90 % band of true mass at fixed radius, exp(α + γ ln R ± 1.645 σ), from the configuration; dotted lines at the true-radius bounds. Right: all 42 observations ±1σ, including the 2 negative masses and the observed radius below 1 R⊕ | slide 4 |
| `results/figures/recovery_initial_posteriors_slide.pdf` | Added for WP1 | Posteriors of α, γ, σ from the saved trace; 90 % equal-tailed credible intervals from the saved summary; true values dashed; labelled "Synthetic data — initial recovery experiment" | not on a slide since the campaign replaced it (backup M3 shows the numbers) |
| `results/figures/recovery_campaign_errors.pdf` | Added for WP1 | Mean error of the posterior mean per scenario and parameter, ± 1.96 SE across datasets, acceptable fits, n per scenario | slide 5 |
| `results/figures/recovery_campaign_inclusion.pdf` | Added for WP1 | Inclusion k/n of the 90 % credible intervals with 95 % Wilson intervals, acceptable and all completed fits, nominal 90 % line | backup M4 |
| `results/figures/recovery_campaign_widths.pdf` | Added for WP1 | Mean 90 % interval width ± 1.96 SE, acceptable and all completed fits | backup M5 |

### Reusable modules

| path | WP1 contribution | public contents |
|---|---|---|
| `src/exoplanets_bayesian/data.py` | Existing team file extended for WP1 (was a docstring-only placeholder) | Paths and selection constants (`SAMPLE_PATH`, `ARXIV_DIR`, `ARXIV_OMITTED`, `RADIUS_MIN`, `RADIUS_MAX`, `BASELINE_NOTE`, `UPPER_LIMIT_NOTE_MEANING`, `UPPER_LIMIT_POLICY`, `SAMPLE_COLUMNS`). arXiv route: `verify_arxiv_package`, `read_arxiv_table2`. Selection and loading: `parse_note_codes`, `select_sample`, `validate_sample`, `load_sample`, `summarise`, `sha256_of`. CDS route, tested on fixtures only: `ensure_raw_files`, `check_readme_layout`, `read_table2`, `read_refs`, `resolve_refs`, `RawDataUnavailable` |
| `src/exoplanets_bayesian/plotting.py` | Existing team file extended for WP1 (was a docstring-only placeholder) | `plot_mass_radius`: the observed mass–radius figure (`title=None` for slides); `plot_synthetic_reference`: truth and observations of a synthetic dataset; `plot_recovery_posteriors`: the recovery figure; `plot_campaign_errors`, `plot_campaign_inclusion`, `plot_campaign_widths`: campaign figures from the summary tables |
| `src/exoplanets_bayesian/validation.py` | Existing team file (cross-validation, work package 3) extended for WP1 | Recovery part only: `RECOVERY_PARAMS`, `RECOVERY_LEVEL`, `model_input` (measurement columns only, truth refused), `recovery_summary` (posterior against truth, equal-tailed interval, R̂, ESS); campaign: `CAMPAIGN_SCENARIOS`, `campaign_plan`, `campaign_dataset` (in memory, paired), `realised_parameters`, `fit_record` (team criteria), `fingerprint`, `run_campaign` (resumable, records failures), `campaign_table`, `summarize_campaign`, `paired_differences` |
| `src/exoplanets_bayesian/simulation.py` | Added for WP1 | `SimulationConfig` (validated settings); `simulate`; `empirical_error_pairs`; `median_mass`, `mean_mass`; `provenance`, `config_from_record`, `write_simulation` (refuses `data/raw` and `data/processed`); `validate_synthetic_observations`, `load_synthetic_observations`, `load_synthetic_truth`, `load_synthetic_config` |

### Execution scripts

| path | WP1 contribution | inputs → actions → outputs | command (repository root) |
|---|---|---|---|
| `scripts/01_prepare_observational_data.py` | Added for WP1 | arXiv package (default) or CDS files (`--source cds`, `--offline`, `--refresh`) → verify hashes, parse, select, validate → the two processed CSVs, the PDF and the generated block in this file. Exit code 2: inputs missing; 1: a check failed; nothing written in either case. Output folders configurable (`--processed-dir`, `--results-dir`, `--readme`) | `python scripts/01_prepare_observational_data.py` |
| `scripts/02_generate_synthetic_data.py` | Added for WP1 | `planet_sample.csv` (uncertainty pairs) → simulate → the three files in `data/simulated/`. Options `--n-planets`, `--alpha`, `--gamma`, `--sigma`, `--seed`, `--r-min`, `--r-max`, `--m-err-scale`, `--r-err-scale`, `--error-source`, `--out-dir` | `python scripts/02_generate_synthetic_data.py` |
| `scripts/08_parameter_recovery.py` | Added for WP1 | the three files in `data/simulated/` (hash-checked) → fit with `models.fit_model`, MCMC seed 2042 → trace, summary CSV, run record, figure (see [Running the initial trial](#running-the-initial-trial)). Options `--draws`, `--tune`, `--chains`, `--seed`, `--sim-dir`, `--results-dir` | `python scripts/08_parameter_recovery.py` |
| `scripts/09_presentation_figures.py` | Added for WP1 | `planet_sample.csv`, `data/simulated/` (hash-checked), the saved trace `results/traces/recovery_initial.nc` with `results/recovery_initial_summary.csv`, and the campaign summaries → six slide and backup figures, no fitting (see [Presentation figures](#presentation-figures)). `--only observed|synthetic|initial|campaign` makes one group | `python scripts/09_presentation_figures.py` |
| `scripts/10_recovery_campaign.py` | Added for WP1 | `planet_sample.csv` (uncertainty pairs) → 90 datasets in memory → fits with `models.fit_model` → records, tables, run record, traces (see [Repeated campaign](#repeated-campaign)). `--replicates N` runs j = 1..N only; resumable | `python scripts/10_recovery_campaign.py` |

### Tests

Run with `python -m pytest tests`; they write only to temporary folders.

| path | WP1 contribution | what it checks |
|---|---|---|
| `tests/conftest.py` | Added for WP1 | Artificial `FAKE-…` fixture rows (negative and zero masses, both radius edges, compound notes, notes 4–6, missing values, zero uncertainty, unparsable note) and a fake CDS ReadMe |
| `tests/test_data.py` | Added for WP1 | Each selection rule on fixtures; negative and zero masses kept; upper-limit bounds kept, not converted; validation failures; plotted coordinates and linear axes; duplicates; CDS layout check, missing files and tampering; `refs.dat` parsing (codes with leading blanks, continuation lines, multiple codes per field); arXiv JSON parsing (`null` → missing, inconsistent note codes); package verification with the three omissions, missing or changed required files, malformed `SOURCE.json`, and no general exemption; script 01 end to end (reproducible, edits only its block, error exits, does not recreate omitted files) |
| `tests/test_real_data.py` | Added for WP1 | On the real package: extracted JSON against the TeX excerpt; every row's decision and first reason against independently applied rules; selected values, notes and references; stage counts; upper-limit rows have bounds only; negative masses and boundary rows; stored CSVs byte-identical to a fresh selection |
| `tests/test_validation.py` | Existing team file (cross-validation) extended for WP1 | Recovery part only: only measurement columns reach the model and truth columns are refused; summary quantiles, interval width and containment against pooled draws; the figure marks each true value; campaign plan and seeds; scenario pairing; team criteria in fit records; resuming, recorded failures and refusal of other configurations; summary formulas and denominators; paired differences; campaign figures plot the summary values |
| `tests/test_simulation.py` | Added for WP1 | Reference defaults; invalid settings and error pairs rejected; reproducibility and seed dependence; counts, identifiers, positivity; pairs preserved and scaled; scenario pairing; negative `m_obs` kept; configuration round trip without timestamps; σ = 0 power law; large-sample statistics of every model stage (fixed seed); truth hidden from the observations loader; real-data folders protected; script 02 byte-reproducible within one environment; stored reference dataset matches its configuration |

### Personal notebook

Mariasole Agazzi's personal exploration notebook (the owner is in the file name). It only calls the
shared package functions; methods and decisions are documented in this file, not in the notebook.

| path | WP1 contribution | contents |
|---|---|---|
| `notebooks/01_mariasole_data_exploration.ipynb` | Added for WP1 | 11 cells: purpose and sources; imports `data` and `plotting.plot_mass_radius`; loads the sample with `load_sample` and the audit; shows column meanings (`SAMPLE_COLUMNS`), the sample and `summarise`, the excluded rows, and the figure. No selection logic of its own. Outputs are not stored (stripped by nbstripout) |

### Documentation and environment

| path | WP1 contribution | contents and use |
|---|---|---|
| `data/README.md` | Added for WP1 | This file: methods, choices, outputs, provenance, simulations, recovery experiments and results, status and inventory. Read before using the data |
| `README.md` | Existing team file extended for WP1 | Root README (setup, team rules). WP1 added a short "Observational data" section pointing here, `simulated/`, `simulation.py`, `tests/` and `presentation/` to the folder tree, and short sections on parameter recovery and the presentation figures |
| `environment.yml` | Existing team file extended for WP1 | Shared conda environment (conda-forge, nodefaults, `pymc=5`, `arviz<1`, …). WP1 added `pytest`; nothing else changed |

### Counts, overlaps and exclusions

| group | files |
|---|---|
| source material, extraction and provenance | 4 |
| processed real data and figure | 3 |
| synthetic observations, truth and configuration | 3 |
| recovery outputs | 10 |
| presentation figures | 6 |
| reusable modules | 4 |
| execution scripts | 5 |
| tests | 5 |
| personal notebook | 1 |
| documentation and environment | 3 |
| **total** | **44** (38 Added for WP1, 6 Existing team file extended for WP1) |

Overlapping contents, all kept deliberately:

- `table2_original_rows.tex` and `table2_arxiv_all_rows.json` hold the same rows, raw and parsed;
  the TeX lets anyone check the parsing.
- `planet_sample.csv` repeats the included rows of `selection_audit.csv`; the sample is the
  model input, the audit the record of every decision.
- The generated summary block repeats counts derivable from the CSVs, in readable form.
- `SOURCE.json` lists hashes for three files that are not delivered (see
  [Source and provenance](#source-and-provenance)); the file is kept unchanged.
- The CDS-route functions in `data.py` produce none of the current outputs; the CDS route was
  run by Theo in his review, and the corrected reference reader is still to be run on real files.
- `fits.csv` and the summaries repeat what is in the per-fit JSON records, in tabular form.
- The root README section is a short pointer to this file.

**Unchanged team infrastructure** (not counted): `pyproject.toml`,
`src/exoplanets_bayesian/__init__.py`, `src/exoplanets_bayesian/models.py` (the shared model of
work package 2, used unchanged by scripts 08 and 10), `.gitignore`.

**Not counted:** the slide sources in `presentation/` (described in their own README),
`.gitkeep` files, caches (`__pycache__`, `*.egg-info`), the conda environment,
editor settings, operating-system files and temporary files.

**Not produced:** a figure of the individual replicate intervals (the per-fit intervals are in
`fits.csv`); simulation-based calibration; campaigns at other parameter settings.
