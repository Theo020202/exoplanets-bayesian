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
  the reference or original 30-replicate campaign datasets has `r_obs` ≤ 0 (smallest value in the
  2× error scenario: 0.018 R⊕), but 10 of the 300 datasets of the 2× error scenario in the
  [final recovery campaign](#final-recovery-campaign-300-datasets-per-scenario) contain one planet with `r_obs` ≤ 0. A model should not take the
  logarithm of `r_obs`: the shared model first used log(`r_obs`) as the starting value of the latent
  radii, so those fits could not start; since commit 43a019e such planets start at the prior centre
  and all ten datasets were fitted.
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

**Status.** The current result is the [final recovery campaign](#final-recovery-campaign-300-datasets-per-scenario): 3 uncertainty
scenarios × 300 paired datasets, one completed fit per dataset, in `results/recovery_final/`
(`python scripts/10_recovery_campaign.py`). It supersedes two [earlier experiments](#earlier-experiments-superseded-files-removed),
whose output files were removed on 2026-12-08. The campaign size and the treatment of diagnostically flagged fits are
**provisional**: not yet confirmed by the group.

The experiments test whether the model recovers α, γ and σ from data generated with known
values. They are controlled: the current generative choices are kept unchanged (log-uniform true
radii in 1–4 R⊕, Gaussian scatter in ln M, Gaussian errors in **linear** mass and radius, paired
uncertainties resampled from the real sample, no cut on observed radius, no clipping of negative
`m_obs`). They do **not** reproduce the full selection process of the real sample (see
[Synthetic data](#synthetic-data)).

### Earlier experiments (superseded, files removed)

Two experiments preceded the final campaign. Their output files and the initial-trial script were
removed from the working tree on 2026-12-08 because the final campaign supersedes them; they remain
in the Git history (commit `aae131f`). Paths of the first campaign's records are kept only as
provenance in `results/recovery_final/manifest.csv` (`historical_record`).

- **Initial trial** (2026-12-07, former `scripts/08_parameter_recovery.py`): one fit of the stored
  seed-42 reference dataset (MCMC seed 2042, team settings). It showed that the shared model runs on
  the synthetic observations and samples cleanly (0 divergences, largest R̂ 1.005, smallest bulk ESS
  1473). α and γ lay inside their 90 % intervals; σ just outside (upper end 0.298), consistent with
  the low realised scatter of that dataset (0.22, see S10). One fit cannot assess bias or interval
  inclusion. Former outputs: `results/recovery_initial_summary.csv`, `results/recovery_initial_run.json`,
  `results/figures/recovery_initial_posteriors.pdf`, `recovery_initial_posteriors_slide.pdf`, and the
  trace `results/traces/recovery_initial.nc` (never committed).
- **First campaign** (2026-12-07, an earlier version of `scripts/10_recovery_campaign.py`): the
  design below with 30 datasets per scenario (90 fits; 86 acceptable). Its 90 records are
  byte-identical to replicates 1–30 of the final set (`source` = `original_30` in `manifest.csv`),
  so its summaries can be recomputed from `results/recovery_final/fits/` (checked on 2026-12-08:
  largest difference 5·10⁻⁷, from rounding in the CSVs). With 30 datasets all mean errors lay within
  2 SE of zero (largest 1.9) and every Wilson interval contained 0.90; the final campaign, about three
  times more precise, replaces its statements "no clearly detected bias" and "every Wilson interval
  contains 0.90". Former outputs: `results/recovery_campaign/` and
  `results/figures/recovery_campaign_{errors,inclusion,widths}.pdf`.

### Final recovery campaign (300 datasets per scenario)

```bash
python scripts/10_recovery_campaign.py      # verify results/recovery_final/ and rewrite its tables (no fitting, seconds)
python scripts/09_presentation_figures.py --only final   # its three figures, from the saved summaries
python scripts/10_recovery_campaign.py --out results/recovery_rerun --replicates 1   # pilot of a fresh run
python scripts/10_recovery_campaign.py --out results/recovery_rerun --jobs 2         # fresh run, 900 fits, about 1 h
```

**Status: exploratory size.** 300 datasets per scenario were chosen on 2026-12-08, **after** the
30-replicate campaign had been run and examined, to reduce the Monte Carlo (finite-replicate)
uncertainty. This is not a pre-specified design and is not documented as group-approved.

**Design.** j = 1, …, 300 indexes one synthetic dataset, generated in memory (no dataset is saved)
with the shared generator; the same j is used in all three scenarios. Data seed 1000 + j
and MCMC seed 2000 + j; N = 42, α = ln 3, γ = 1.3, σ = 0.3, log-uniform true radii in 1–4 R⊕,
resampled uncertainty pairs; scale factors 0.5, 1, 2 applied to reported and drawn errors; scenarios
paired (same true planets, uncertainty-pair sources and standardised noise draws; checked for all
300 replicates, largest difference of the standardised residuals 2.4·10⁻¹⁴): **300 independent
datasets per scenario**, not 900. Shared model with team priors, 4 chains × 1000 draws after 1000
tuning steps, `target_accept` = 0.95; only `m_obs`, `m_err`, `r_obs`, `r_err` reach the model.
Estimators, interval, diagnostic criteria and summary methods are those fixed before the first
campaign's first fit (stored in `results/recovery_final/config.json`, `design`).

**Provenance (consolidated, not refitted).** The result set was assembled on 2026-12-08 from three
executions of this design; `config.json` (`provenance`) keeps their commands, commits, source
hashes, software versions and run times, and `manifest.csv` links every record to its execution:

| execution | replicates | fits in the final set | `models.py` | run at commit |
|---|---|---|---|---|
| first campaign | 1–30 | 90 | before the fix | `fecfcab` (sources then uncommitted) |
| extension | 31–300 | 800 (+ 10 that failed to start) | before the fix | `aae131f` |
| initialisation follow-up | the 10 failed datasets | 10 | after the fix (`43a019e`) | `2fbde1d` |

Each record is a byte copy of the record written when the fit ran, with its original fingerprint
(which includes the `models.py` hash of that time); records are not relabelled as produced by the
current code. **Initialisation fix:** ten 2× datasets (double j = 94, 99, 108, 126, 177, 185, 210,
214, 220, 273) each contain one planet with a measured radius ≤ 0 (−0.68 to −0.006 R⊕; the true
radius is positive, but a Gaussian measurement with doubled error can fall below zero). Their first
attempts stopped before sampling because the latent ln R started at log(`r_obs`). Theo's commit
`43a019e` starts such planets at the prior centre (ln 2) and leaves every other starting value, the
likelihood, priors and parameterisation unchanged; for all 890 other datasets the starting point
was verified to be identical before and after the fix, so those fits were kept. Each of the ten
datasets was then fitted **once** more with its original seeds and settings (no further retries);
all ten completed, nine pass the diagnostics. `config.json` (`attempt_history`) lists the ten
failed first attempts and the selected follow-up: **910 execution attempts for 900 datasets**. A
fresh run of script 10 uses the current code throughout and is not promised to reproduce the
consolidated fits bit for bit.

| scenario | datasets | completed | acceptable | flagged | execution attempts |
|---|---|---|---|---|---|
| ×0.5 | 300 | 300 | 278 | 22 | 300 |
| ×1 | 300 | 300 | 296 | 4 | 300 |
| ×2 | 300 | 300 | 291 | 9 | 310 |

*Flagged* = completed but failing at least one primary criterion (values compared unrounded; list in
`flagged_fits.csv`), unresolved and kept, never reclassified: ×0.5: 20 with largest R̂ ≥ 1.01 (up
to 1.0165) and 2 with smallest bulk ESS below 400; ×1: 3 with R̂ ≥ 1.01 and 1 with one divergence;
×2: 8 with one divergence each and 1 (a refitted dataset) with tail ESS 243 < 400. Secondary
criteria: 8 draws reached the maximum tree depth (7 in half j = 142, 1 in reference j = 264, both
otherwise acceptable); the smallest BFMI is 0.69. Every dataset has a completed fit, so no dataset is
missing from the summaries; the remaining difference between the two sets of summaries is the
diagnostic filtering of the 35 flagged fits.

**Results.** Error = posterior mean − true value. Monte Carlo uncertainty: SE = sd/√n for the mean
error and the mean width, delta method for the RMSE, 95 % Wilson interval for inclusion. Main
columns: diagnostically acceptable fits; last three columns: all completed fits.

| parameter | scenario | n | mean error ± SE | error / SE | RMSE ± SE | mean 90 % width | inclusion k/n (95 % Wilson) | all completed: n | mean error ± SE | inclusion k/n (95 % Wilson) |
|---|---|---|---|---|---|---|---|---|---|---|
| α | ×0.5 | 278 | −0.028 ± 0.008 | −3.5 | 0.138 ± 0.006 | 0.422 | 242/278 = 0.871 (0.826–0.905) | 300 | −0.030 ± 0.008 | 261/300 = 0.870 (0.827–0.903) |
| α | ×1 | 296 | −0.049 ± 0.010 | −4.8 | 0.185 ± 0.008 | 0.553 | 257/296 = 0.868 (0.825–0.902) | 300 | −0.051 ± 0.010 | 261/300 = 0.870 (0.827–0.903) |
| α | ×2 | 291 | −0.088 ± 0.014 | −6.2 | 0.257 ± 0.010 | 0.784 | 260/291 = 0.893 (0.853–0.924) | 300 | −0.089 ± 0.014 | 268/300 = 0.893 (0.853–0.923) |
| γ | ×0.5 | 278 | +0.027 ± 0.009 | +3.1 | 0.147 ± 0.006 | 0.486 | 249/278 = 0.896 (0.854–0.926) | 300 | +0.031 ± 0.008 | 269/300 = 0.897 (0.857–0.926) |
| γ | ×1 | 296 | +0.045 ± 0.011 | +4.2 | 0.188 ± 0.008 | 0.603 | 254/296 = 0.858 (0.814–0.893) | 300 | +0.046 ± 0.011 | 258/300 = 0.860 (0.816–0.895) |
| γ | ×2 | 291 | +0.074 ± 0.014 | +5.3 | 0.250 ± 0.010 | 0.814 | 257/291 = 0.883 (0.841–0.915) | 300 | +0.074 ± 0.014 | 265/300 = 0.883 (0.842–0.915) |
| σ | ×0.5 | 278 | +0.005 ± 0.003 | +1.6 | 0.047 ± 0.002 | 0.159 | 254/278 = 0.914 (0.875–0.941) | 300 | +0.006 ± 0.003 | 274/300 = 0.913 (0.876–0.940) |
| σ | ×1 | 296 | +0.007 ± 0.004 | +1.8 | 0.063 ± 0.003 | 0.212 | 270/296 = 0.912 (0.874–0.939) | 300 | +0.007 ± 0.004 | 274/300 = 0.913 (0.876–0.940) |
| σ | ×2 | 291 | −0.000 ± 0.005 | −0.0 | 0.093 ± 0.003 | 0.326 | 265/291 = 0.911 (0.872–0.938) | 300 | −0.003 ± 0.005 | 274/300 = 0.913 (0.876–0.940) |

**Reading.**

- **α and γ: systematic shifts.** In every scenario the posterior mean of α lies below and that of
  γ above the generating value, by 3.1–6.2 SE for acceptable fits (3.6–6.4 SE for all completed
  fits): α −0.028, −0.049, −0.088 and γ +0.027, +0.045, +0.074 for ×0.5, ×1, ×2. The shifts grow
  with the measurement uncertainty and have opposite signs; across datasets the posterior means of α
  and γ are strongly anticorrelated (−0.90 to −0.92 per scenario), so the two shifts are not
  independent observations. This correlation does not establish their cause. They are small
  relative to the spread of the estimates (|mean error| = 0.19–0.34 of the RMSE) but not compatible
  with zero.
- **σ:** mean errors within 2 SE of zero for acceptable fits (largest |error|/SE 1.8); for all
  completed fits of ×0.5 the ratio is 2.3 (+0.006 ± 0.003).
- **Inclusion of the 90 % intervals:** α 0.87–0.89, γ 0.86–0.90, σ 0.91. For γ ×1 the Wilson
  interval excludes 0.90 (0.814–0.893 acceptable, 0.816–0.895 all completed); the other eight
  contain 0.90, those of α ×0.5 and ×1 only just. With n ≈ 300 the binomial SE is about 2
  percentage points.
- **Precision:** interval widths and RMSE grow with the measurement uncertainty. Paired with ×1
  (`paired_differences.csv`, 300 pairs each), the 90 % interval narrows with ×0.5 by 0.130 ± 0.003
  (α), 0.116 ± 0.003 (γ), 0.053 ± 0.001 (σ) and widens with ×2 by 0.230 ± 0.004, 0.210 ± 0.004,
  0.115 ± 0.002; absolute errors behave alike.
- **Acceptable versus all completed fits:** they differ by at most 0.0032 in mean error, 0.0019 in
  mean width and 0.0027 in inclusion, so diagnostic filtering does not drive these results.

**Comparison with the first 30 replicates** (descriptive only: the 300 include the original 30;
the 30-replicate numbers are recomputable from replicates 1–30 of this set).
The SEs of the mean errors are about 2.8 times smaller (γ ×1: 0.030 → 0.011). The mean errors of α
and γ are larger in magnitude in every scenario and lie 3.1–6.2 SE from zero instead of within 2 SE.
Inclusion of α and γ falls from 0.93–1.00 to 0.86–0.90; mean widths change by at most 0.018
(acceptable fits) and 0.021 (all completed fits).

**Possible causes (hypotheses, not tested).**

- *Prior pull:* the team priors are centred at α = 0.5 and γ = 1.5, below and above the generating
  values ln 3 ≈ 1.10 and 1.3. A posterior mean is pulled toward the prior mean, more strongly when
  the data are less informative; this matches the signs and the growth with measurement noise.
  It could be tested by refitting with recentred or wider priors; this was not done.
- *Radius-prior mismatch:* the latent-radius prior Normal(ln 2, 0.5) differs from the generator's
  log-uniform radii (see [Synthetic data](#synthetic-data)); shrinkage of noisy latent radii can
  affect the slope, more so with larger radius errors. Not tested.
- The α and γ shifts should not be counted as two independent findings: their estimates are
  strongly anticorrelated across datasets. The correlation and the opposite signs are compatible
  with a single cause acting on both, but they do not identify it.
- Diagnostic filtering is unlikely to be the cause (see the comparison of acceptable and all
  completed fits).
- 90 % posterior intervals need not have 90 % frequentist coverage at one fixed parameter value;
  inclusion below 90 % for α and γ is consistent with the shifts.

**Outputs** (`results/recovery_final/`, self-contained): `config.json` (design, estimators,
criteria, summary methods, totals, `attempt_history`, `provenance`, consolidation method),
`manifest.csv` (one row per dataset: fit id, scenario, seeds, source execution, historical record
path, record path and SHA-256, original fingerprint, `models.py` hash, run commit, status,
acceptability, trace path and SHA-256), `fits/<fit_id>.json` (900 records), `fits.csv` (900 fits ×
parameter, with `source` and `trace`), `counts.csv`, `flagged_fits.csv`, `summary_completed.csv`,
`summary_acceptable.csv`, `paired_differences.csv` and `run.json` (one entry per invocation of
script 10). Traces: `results/traces/recovery_final/<fit_id>.nc`, one per final fit (900, about
3.2 GB, ignored by Git). `python scripts/10_recovery_campaign.py` checks every record against its
SHA-256 in `manifest.csv` and its spec against the design before rewriting the tables; it never
fits into this folder.

**Figures** (script 09, from `summary_acceptable.csv` and `summary_completed.csv`; no traces
needed): `python scripts/09_presentation_figures.py --only final` writes
`results/figures/recovery_campaign_300_errors_talk.pdf` (mean error ± 1.96 SE across datasets, not
posterior intervals; acceptable fits), `recovery_campaign_300_inclusion_talk.pdf` (k/n with 95 %
Wilson intervals, nominal 90 % line, acceptable and all completed fits) and
`recovery_campaign_300_widths_talk.pdf` (mean width ± 1.96 SE, both sets of fits). They are drawn
at slide size without notes; the slides give the denominators. They regenerate byte-identically in
the recorded environment (checked with `--out-dir` into a temporary folder).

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
median as well. Failed fits are counted as attempted and never as interval misses; none occurred
in the first campaign, and in the [final recovery campaign](#final-recovery-campaign-300-datasets-per-scenario) every dataset has a completed fit
(the ten failed first attempts are kept in its attempt history). The final campaign also records,
per scenario, datasets, completed, failed, acceptable and flagged fits and execution attempts
(`counts.csv`), and per fit its source execution and trace path.

### Interpretation limits

- 30 datasets per scenario give an initial assessment only; inclusion rates are estimated with
  limited precision (binomial standard error about 5.5 percentage points at 90 % with n = 30). The
  final campaign (about 2 points with n ≈ 300) shows that the first campaign could not detect
  shifts of the size found.
- The final size of 300 datasets per scenario is **exploratory**: decided after the first results
  had been examined, not pre-specified, not documented as group-approved. The causes proposed for
  the α and γ shifts are hypotheses that have not been tested.
- Ten ×2 datasets were fitted after the initialisation fix, with the other 890 fits kept from
  before it; the fix changes only their starting values, so the final set describes one statistical
  model, but it was not produced by a single run of the current code.
- 90 % posterior intervals are not guaranteed to have 90 % frequentist coverage at every fixed
  true parameter value; the campaign measures coverage at one parameter point.
- This is a recovery study at fixed true parameters. It is distinct from simulation-based
  calibration, which draws the parameters from the prior.
- One generating setting (α = ln 3, γ = 1.3, σ = 0.3, N = 42) only; no statement about other
  parameter values, sample sizes or radius ranges.
- The generator's log-uniform true radii differ from the model's prior on latent radii, and the
  simulation applies no observational selection, unlike the real sample.
- The use of the acceptable fits for the main numbers (86 of 90 in the first campaign; 865 of 900
  in the final campaign) is provisional; all completed fits are reported. The 35 flagged final fits
  are unresolved.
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
| S10 | Scientific reference dataset comparable in size to the real sample | COMPLETE | `data/simulated/`: 42 planets, reference configuration. Its realised scatter is low: the true ln-mass residuals ln M_true − α − γ ln R_true have sd 0.22, not 0.3 (below 1 % probability for 42 planets; recomputable from `synthetic_truth.csv`) | automated: `test_stored_reference_dataset_matches_configuration` | – |
| S11 | Synthetic measurement columns and units compatible with the real-data interface | COMPLETE (columns) | Same names and units for `m_obs`, `m_err`, `r_obs`, `r_err`. The full schemas differ: `sim_id` replaces `source_row`, and there are no notes or references | `OBS_COLUMNS` in `simulation.py` | – (generated datasets of the same format are fitted by the shared model in the recovery campaign, R01) |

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

Earlier experiments (one initial fit and a 30-replicate campaign, 2026-12-07) are superseded and their
files removed; the [final recovery campaign](#final-recovery-campaign-300-datasets-per-scenario) (300 datasets per scenario, 900 fits) was completed and consolidated on 2026-12-08;
see [Parameter-recovery experiments](#parameter-recovery-experiments). Campaign size and the
treatment of flagged fits are provisional until confirmed by the group.

| ID | requirement | status | implemented or completed | supporting file, function or verification | remaining action, dependency or decision |
|---|---|---|---|---|---|
| R01 | Connect the generator to the shared Bayesian model | COMPLETE | The synthetic observations are fitted with the unchanged `models.fit_model`; model and generator agree on natural logarithms, Earth units, scatter in ln M, linear Gaussian measurement errors and the meaning of α, γ, σ; latent-radius prior mismatch documented under [Synthetic data](#synthetic-data) | `scripts/10_recovery_campaign.py`, `validation.model_input` | – |
| R02 | Pass only simulated observations and uncertainties; keep truth separate | COMPLETE | Only `m_obs`, `m_err`, `r_obs`, `r_err` reach the model; truth columns refused; truth used only after the fit | `validation.model_input`, `validation.run_campaign`; automated: `test_model_input_keeps_only_measurements`, `test_run_campaign_resumes_records_failures_and_refuses_other_configs`, `test_observation_loader_hides_truth` | – |
| R03 | Run the model on simulated datasets | COMPLETE | Final campaign: 900 datasets, 900 completed fits (910 execution attempts, including 10 initialisation failures refitted after the fix); the first 30-replicate campaign is part of it | `results/recovery_final/config.json`, `manifest.csv`, `run.json` | – |
| R04 | Obtain posteriors for α, γ, σ | COMPLETE | Posteriors of all 900 final fits saved as traces; summaries in the CSVs | `results/traces/` (not committed), `results/recovery_final/fits.csv` | – |
| R05 | Compare posterior estimates with generating truth | COMPLETE | Mean signed error and RMSE of the posterior mean per scenario and parameter, with Monte Carlo SE | `validation.summarize_campaign`; `summary_acceptable.csv`, `summary_completed.csv`; automated: `test_summarize_campaign_counts_and_formulas` | – |
| R06 | Examine credible intervals and estimation precision | COMPLETE | Equal-tailed 90 % intervals: mean width and inclusion k/n with Wilson intervals; paired width differences between scenarios | `summary_*.csv`, `paired_differences.csv`; automated: `test_paired_differences_use_replicates_completed_in_both` | – |
| R07 | Repeat recovery across realisations, with an agreed manageable campaign size | COMPLETE (size provisional) | 3 scenarios × 300 paired datasets, seeds 1000 + j / 2000 + j; one canonical result set with manifest and provenance; resumable, fingerprint-checked runner for fresh executions | [Final recovery campaign](#final-recovery-campaign-300-datasets-per-scenario); `scripts/10_recovery_campaign.py`; `validation.campaign_plan`, `run_campaign`; automated: `test_campaign_plan_seeds_and_ids`, `test_campaign_scenarios_are_paired`, `test_extended_plan_keeps_original_specs_and_seed_mapping`, `test_run_campaign_resumes_records_failures_and_refuses_other_configs` | Group confirmation of the campaign size (300 chosen after the first results; not group-approved) |
| R08 | Assess informativeness at about 42 planets | COMPLETE | RMSE and interval widths at N = 42 for three noise levels | [Final recovery campaign](#final-recovery-campaign-300-datasets-per-scenario) | – |
| R09 | Examine reduced and increased measurement uncertainties | COMPLETE | Error scales 0.5, 1 and 2, paired by dataset; widths and RMSE grow with the scale | `paired_differences.csv`; `recovery_campaign_300_widths_talk.pdf` | – |
| R10 | Tables and figures comparing truth, estimates and uncertainty | COMPLETE | Detailed and summary tables; figures of mean error, inclusion and width at slide size | `results/recovery_final/`, `results/figures/recovery_campaign_300_*_talk.pdf`; `plotting.plot_campaign300_*_talk`; automated: `test_talk_figures_plot_the_summary_values_without_notes` | Individual replicate-interval figure not made (data in `fits.csv`) |
| R11 | Explain which parameters are recovered well or weakly constrained | COMPLETE (causes open) | 30 replicates: no shift detected. 300 replicates (exploratory): α below and γ above the generating values by 3.1–6.2 SE (acceptable fits), growing with noise; σ without clear shift; inclusion of α and γ 0.86–0.90 (one Wilson interval excludes 0.90); precision degrades with noise; causes stated as hypotheses; limits stated | [Earlier experiments](#earlier-experiments-superseded-files-removed), [Final recovery campaign](#final-recovery-campaign-300-datasets-per-scenario), [Interpretation limits](#interpretation-limits) | Causes of the α and γ shifts not investigated (hypotheses: prior pull, radius-prior mismatch) |
| R12 | Coordinate sampling problems with work packages 2 and 4 before interpreting | PARTIAL | Team settings and criteria applied. Final campaign: 35 flagged of 900 completed fits (mostly R̂ ≥ 1.01 with half errors), reported and kept, main numbers from the 865 acceptable fits with all 900 completed fits shown. The initialisation failure with non-positive `r_obs` was reported to work package 2 and fixed by Theo (commit 43a019e); the ten affected datasets were refitted once | `results/recovery_final/flagged_fits.csv`, `config.json` (`attempt_history`); [Final recovery campaign](#final-recovery-campaign-300-datasets-per-scenario) | Group agreement on the treatment of flagged fits |

### D. Group usability and communication

| ID | requirement | status | implemented or completed | supporting file, function or verification | remaining action, dependency or decision |
|---|---|---|---|---|---|
| U01 | Reusable functionality in shared package modules | COMPLETE | `data.py`, `plotting.py`, `simulation.py`; scripts and notebook import them instead of copying code | [Reusable modules](#reusable-modules) | – |
| U02 | Exploration in the personal notebook | COMPLETE | `notebooks/01_mariasole_data_exploration.ipynb`, using shared functions only; outputs not stored | one-off: executed in a fresh kernel on 2026-11-04 | – |
| U03 | Scripts reproducing the existing final tables and figures | COMPLETE | Scripts 01 and 02 regenerate every current output byte for byte (script 02: in the recorded environment; other platforms can differ in the last floating-point digit, see [Regenerating and loading](#regenerating-and-loading)) | automated: `test_script_end_to_end_on_fixtures`, `test_script_reproducible_bytes`, `test_processed_files_match_fresh_selection`; one-off 2026-11-04: both scripts run twice in an isolated copy | Script 10 is resumable and seeded; a full bitwise rerun of the campaign was not performed, but the three fits of j = 1 were refitted on 2026-12-08 and matched their stored records apart from the elapsed time; script 09 regenerates the six slide figures from saved files |
| U04 | Document environment, dependencies, seeds and execution commands | PARTIAL | `environment.yml` (pytest added for WP1); commands in [Reproducing](#reproducing) and [Regenerating and loading](#regenerating-and-loading); seeds documented | Checked in the existing shared environment | Setup of a clean environment from `environment.yml`: NOT VERIFIED. If bare `python` does not resolve to the environment's interpreter (e.g. pyenv shims ahead of conda on `PATH`), call that interpreter by its full path |
| U05 | Prepare and share datasets and interfaces with the model and cross-validation developers | COMPLETE | Files and loaders merged into `main` with PR #1. Real sample used by the team's scripts 03–06 through `load_sample`; synthetic datasets fitted by the shared model in script 10 | `scripts/03`–`06`, `scripts/10_recovery_campaign.py` | Share the recovery work (this branch) with the group |
| U06 | Report contribution on data, simulations and recovery | DEFERRED | Not started, by decision | – | Recovery results now exist |
| U07 | Prepare and present the results | PARTIAL | Five slides and backup slides M1, M2, M4–M7 for the presentation of 9 December 2026, with their figures; slide 5 and M4–M7 show the final campaign (the historical backups M3 and M8 were removed on 2026-12-08) | [`presentation/`](../presentation/README.md); script 09 | Rehearsal and presentation |
| U08 | Overall report revision and individual contribution statement | DEFERRED | Not started, by decision | – | – |

### Remaining work

- **Can still be done independently:** run the corrected CDS reference reader on the real
  `refs.dat` (`--source cds`); compare with the published ApJ table; set up a clean environment
  from `environment.yml` and run the tests.
- **Decisions to agree with the group:** confirm the campaign size (30 datasets per scenario, or
  the exploratory 300) and the use of the acceptable fits for the main numbers (865 of 900 in the
  final campaign; all completed fits are reported); whether the
  diagnostic criteria should also include tree depth and BFMI (Eleni's slide lists them; all
  first-campaign fits pass them; in the final campaign 8 draws in 2 otherwise acceptable fits reached
  the maximum tree depth).
- **Open questions from the final campaign:** the cause of the α and γ shifts (hypotheses: prior
  pull, radius-prior mismatch; e.g. refits with recentred or wider priors); the 35 unresolved
  diagnostic flags.
- **Possible extensions (not started):** other generating
  settings or sample sizes, simulated observational selection, simulation-based calibration.
- **Deferred:** report section and contribution statement (U06, U08).
- **Publication:** review and merge of the feature branch into `main` with the group.

## File inventory and purpose

Every file added or modified for work package 1 that currently exists, relative to the
repository root. The counts are maintained by hand (as of 2026-12-08).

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

The final campaign is verified and summarised by script 10 (see
[Final recovery campaign](#final-recovery-campaign-300-datasets-per-scenario)). The outputs of the
[earlier experiments](#earlier-experiments-superseded-files-removed) were removed on 2026-12-08.

| path | WP1 contribution | contents | use |
|---|---|---|---|
| `results/recovery_final/config.json` | Added for WP1 | Design, estimators, interval, diagnostic criteria (variables checked) and summary methods; status of the campaign size; totals (900 datasets, 910 attempts); `attempt_history` of the ten initialisation failures with the fix commit and the selected follow-up; `provenance` of the three executions (commands, commits, source hashes, software, run times, compatibility checks of the follow-up); consolidation method | self-contained description; checked by script 10 |
| `results/recovery_final/manifest.csv` | Added for WP1 | 900 rows (one per dataset): fit id, scenario, scale, replicate, seeds, source execution, historical record path, record path and SHA-256, original fingerprint, `models.py` hash, run commit, status, acceptability, trace path and SHA-256 | provenance and integrity of the records |
| `results/recovery_final/fits/` | Added for WP1 | 900 JSON records, byte copies of the records written when the fits ran (`<scenario>_j<NN>.json`; the ten refitted datasets `double_j<NN>_initfix1.json`) | execution records |
| `results/recovery_final/fits.csv` | Added for WP1 | 2700 rows (fit × parameter) with all per-fit quantities, source execution and trace path | detailed table |
| `results/recovery_final/counts.csv` | Added for WP1 | 3 rows (scenario): planned datasets, datasets with a record, completed, failed, acceptable, flagged, execution attempts, missing | counts |
| `results/recovery_final/flagged_fits.csv` | Added for WP1 | The 35 completed fits failing a primary criterion, with their diagnostics | diagnostic record |
| `results/recovery_final/summary_completed.csv`, `summary_acceptable.csv` | Added for WP1 | 9 rows each (scenario × parameter): counts, mean error, RMSE, width, inclusion, with Monte Carlo SE and Wilson interval; 300 planned per scenario | summary tables |
| `results/recovery_final/paired_differences.csv` | Added for WP1 | Paired differences of the absolute error and the width, half and double versus reference (300 pairs each) | scenario comparison |
| `results/recovery_final/run.json` | Added for WP1 | One entry per invocation of script 10: command, mode, git commit, source hashes and change flags, input hash, software, counts, run time | provenance of the tables |

The posterior traces `results/traces/recovery_final/<fit_id>.nc` (one per final fit, moved there from the executions'
folders, SHA-256 in `manifest.csv`) are ignored by Git (`results/traces/*`, `*.nc`); they are not
counted below. A fresh run of script 10 writes its own traces to `results/traces/<output folder>/`.

### Presentation figures

Made by script 09 from saved results only: no fitting, so they match the recorded numbers
exactly. The current slides use the six `*_talk` figures, drawn at their size on the slide (9–10 pt
text, no notes): `--only talk` (slides 1 and 4) and `--only final` (slide 5, backups M4 and M5; from
the final campaign's summaries, no traces needed). Script 09 makes no other figures; the earlier
slide figures were removed on 2026-12-08. `--out-dir` writes
elsewhere. Team colours, no figure titles. The slide sources are in
[`presentation/`](../presentation/README.md).

| path | WP1 contribution | contents | use |
|---|---|---|---|
| `results/figures/mass_radius_observed_talk.pdf` | Added for WP1 | All 42 planets, ±1σ in both directions, linear axes, negative masses at their measured values (orange), at slide size | slide 1 |
| `results/figures/synthetic_truth_talk.pdf`, `synthetic_observations_talk.pdf` | Added for WP1 | The stored seed-42 reference dataset in two panels with the same axes: true planets with the median exp(α) R^γ and the 90 % band of true mass at fixed radius; the same planets observed ±1σ with the same median | slide 4 |
| `results/figures/recovery_campaign_300_errors_talk.pdf` | Added for WP1 | Final campaign: average of (posterior mean − true) per scenario and parameter, ± 1.96 SE across datasets (not posterior intervals), acceptable fits | slide 5 |
| `results/figures/recovery_campaign_300_inclusion_talk.pdf` | Added for WP1 | Final campaign: inclusion k/n of the 90 % credible intervals with 95 % Wilson intervals and nominal 90 % line, acceptable and all completed fits | backup M4 |
| `results/figures/recovery_campaign_300_widths_talk.pdf` | Added for WP1 | Final campaign: mean 90 % interval width ± 1.96 SE, acceptable and all completed fits | backup M5 |

### Reusable modules

| path | WP1 contribution | public contents |
|---|---|---|
| `src/exoplanets_bayesian/data.py` | Existing team file extended for WP1 (was a docstring-only placeholder) | Paths and selection constants (`SAMPLE_PATH`, `ARXIV_DIR`, `ARXIV_OMITTED`, `RADIUS_MIN`, `RADIUS_MAX`, `BASELINE_NOTE`, `UPPER_LIMIT_NOTE_MEANING`, `UPPER_LIMIT_POLICY`, `SAMPLE_COLUMNS`). arXiv route: `verify_arxiv_package`, `read_arxiv_table2`. Selection and loading: `parse_note_codes`, `select_sample`, `validate_sample`, `load_sample`, `summarise`, `sha256_of`. CDS route, tested on fixtures only: `ensure_raw_files`, `check_readme_layout`, `read_table2`, `read_refs`, `resolve_refs`, `RawDataUnavailable` |
| `src/exoplanets_bayesian/plotting.py` | Existing team file extended for WP1 (was a docstring-only placeholder) | `plot_mass_radius`: the observed mass–radius figure (`title=None` for slides); `plot_synthetic_reference`: truth and observations of a synthetic dataset in one figure; `plot_recovery_posteriors`: posteriors of one recovery fit against the true values (both reusable, not used by the current scripts); talk versions at slide size: `TALK_RC`, `plot_synthetic_panel`, `plot_campaign300_errors_talk`, `plot_campaign300_inclusion_talk`, `plot_campaign300_widths_talk` |
| `src/exoplanets_bayesian/validation.py` | Existing team file (cross-validation, work package 3) extended for WP1 | Recovery part only: `RECOVERY_PARAMS`, `RECOVERY_LEVEL`, `model_input` (measurement columns only, truth refused), `recovery_summary` (posterior against truth, equal-tailed interval, R̂, ESS); campaign: `CAMPAIGN_SCENARIOS`, `campaign_plan`, `campaign_dataset` (in memory, paired), `realised_parameters`, `fit_record` (team criteria), `fingerprint`, `run_campaign` (resumable, records failures), `campaign_table`, `summarize_campaign`, `paired_differences`; extension: `EXTENDED_REPLICATES`, `campaign_plan(…, first=…)`, `check_extension_dirs`, `verify_parent_records`, `check_records_dir`, `campaign_pairing_check`, `campaign_counts`, `compare_summaries`; follow-up helpers used for the initialisation follow-up and its consolidation: `regenerated_dataset_checks`, `followup_plan`, `followup_view`, `followup_counts` |
| `src/exoplanets_bayesian/simulation.py` | Added for WP1 | `SimulationConfig` (validated settings); `simulate`; `empirical_error_pairs`; `median_mass`, `mean_mass`; `provenance`, `config_from_record`, `write_simulation` (refuses `data/raw` and `data/processed`); `validate_synthetic_observations`, `load_synthetic_observations`, `load_synthetic_truth`, `load_synthetic_config` |

### Execution scripts

| path | WP1 contribution | inputs → actions → outputs | command (repository root) |
|---|---|---|---|
| `scripts/01_prepare_observational_data.py` | Added for WP1 | arXiv package (default) or CDS files (`--source cds`, `--offline`, `--refresh`) → verify hashes, parse, select, validate → the two processed CSVs, the PDF and the generated block in this file. Exit code 2: inputs missing; 1: a check failed; nothing written in either case. Output folders configurable (`--processed-dir`, `--results-dir`, `--readme`) | `python scripts/01_prepare_observational_data.py` |
| `scripts/02_generate_synthetic_data.py` | Added for WP1 | `planet_sample.csv` (uncertainty pairs) → simulate → the three files in `data/simulated/`. Options `--n-planets`, `--alpha`, `--gamma`, `--sigma`, `--seed`, `--r-min`, `--r-max`, `--m-err-scale`, `--r-err-scale`, `--error-source`, `--out-dir` | `python scripts/02_generate_synthetic_data.py` |
| `scripts/09_presentation_figures.py` | Added for WP1 | `planet_sample.csv`, `data/simulated/` (hash-checked) and `results/recovery_final/summary_*.csv` → the six slide figures (`--only talk`, `--only final`); no fitting (see [Presentation figures](#presentation-figures)). `--out-dir` writes elsewhere | `python scripts/09_presentation_figures.py --only final` |
| `scripts/10_recovery_campaign.py` | Added for WP1 | The final campaign. Default: verifies `results/recovery_final/` (record SHA-256 against `manifest.csv`, specs against the design) and rewrites its tables, no fitting. With `--out <folder>`: a fresh execution of the 900 fits with the current code (datasets in memory, `models.fit_model`, records, tables, run record, traces), resumable and fingerprint-checked; `--replicates N` (pilot), `--jobs K` (see [Final recovery campaign](#final-recovery-campaign-300-datasets-per-scenario)) | `python scripts/10_recovery_campaign.py`; `python scripts/10_recovery_campaign.py --out results/recovery_rerun --jobs 2` |

### Tests

Run with `python -m pytest tests`; they write only to temporary folders.

| path | WP1 contribution | what it checks |
|---|---|---|
| `tests/conftest.py` | Added for WP1 | Artificial `FAKE-…` fixture rows (negative and zero masses, both radius edges, compound notes, notes 4–6, missing values, zero uncertainty, unparsable note) and a fake CDS ReadMe |
| `tests/test_data.py` | Added for WP1 | Each selection rule on fixtures; negative and zero masses kept; upper-limit bounds kept, not converted; validation failures; plotted coordinates and linear axes; duplicates; CDS layout check, missing files and tampering; `refs.dat` parsing (codes with leading blanks, continuation lines, multiple codes per field); arXiv JSON parsing (`null` → missing, inconsistent note codes); package verification with the three omissions, missing or changed required files, malformed `SOURCE.json`, and no general exemption; script 01 end to end (reproducible, edits only its block, error exits, does not recreate omitted files) |
| `tests/test_real_data.py` | Added for WP1 | On the real package: extracted JSON against the TeX excerpt; every row's decision and first reason against independently applied rules; selected values, notes and references; stage counts; upper-limit rows have bounds only; negative masses and boundary rows; stored CSVs byte-identical to a fresh selection |
| `tests/test_validation.py` | Existing team file (cross-validation) extended for WP1 | Recovery part only: only measurement columns reach the model and truth columns are refused; summary quantiles, interval width and containment against pooled draws; the recovery-posterior figure marks each true value; campaign plan and seeds; scenario pairing; team criteria in fit records; resuming, recorded failures and refusal of other configurations; summary formulas and denominators; paired differences; extension: original specs and seed mapping kept in the 300-replicate plan, reuse only of compatible parent records, output kept apart from the parent, foreign records and partial files detected, resumption after interruption, pairing over many replicates, counts and denominators with reused and failed fits, comparison table; follow-up plan, view, counts and regenerated-dataset checks; talk figures plot the summary values (± 1.96 SE bars, Wilson intervals) without notes; synthetic panels share their limits and show every planet |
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
| execution scripts | 4 |
| tests | 5 |
| personal notebook | 1 |
| documentation and environment | 3 |
| **total** | **43** (37 Added for WP1, 6 Existing team file extended for WP1) |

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
work package 2, used by script 10; changed only by Theo's initialisation fix 43a019e),
`.gitignore`.

**Not counted:** the slide sources in `presentation/` (described in their own README),
`.gitkeep` files, caches (`__pycache__`, `*.egg-info`), the conda environment,
editor settings, operating-system files and temporary files.

**Not produced:** a figure of the individual replicate intervals (the per-fit intervals are in
`fits.csv`); simulation-based calibration; campaigns at other parameter settings.
