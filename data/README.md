# Observational data (WP1)

This is the single reference for the observational dataset used by the Bayesian model. The
sample is selected from **Table 2 of Wolfgang, Rogers & Ford (2016), taken from the paper's
original arXiv v2 source**. The CDS/VizieR catalogue files (J/ApJ/825/19) were **not**
downloaded or compared; see [Not done](#not-done).

Results:

| file | content |
|---|---|
| [`processed/planet_sample.csv`](processed/planet_sample.csv) | final sample for the model, original table order |
| [`processed/selection_audit.csv`](processed/selection_audit.csv) | every source row, with the inclusion/exclusion decision and its reason |
| [`../results/figures/mass_radius_observed.pdf`](../results/figures/mass_radius_observed.pdf) | observed mass vs radius with ±1σ error bars, linear axes |
| this file | documentation; the sample summary below is generated from the data |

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
| `ref_1_text`, `ref_mr_text` | string | `refs.dat` text on the CDS route only; empty here | – |

`selection_audit.csv` has one row per source row with `status` (included / excluded /
unresolved), `reason` (first failing rule), the values as printed, and `mass_upper_bound_note`.
That flag is True for rows flagged by notes 4–6 (upper-limit information), whose `m_err` is
not a measurement standard deviation.

## Sample summary (generated)

Generated from the real data by the preparation script; do not edit by hand.

<!-- BEGIN GENERATED SAMPLE SUMMARY: written by scripts/01_prepare_observational_data.py, do not edit -->
Input route: `arxiv`. Independent arXiv checks: all agree.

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

On every run the selection is compared with the independent selection shipped with the input
package (`independent_*.json`). The comparison covers every row's identity, inclusion and
reason; every selected name, its order and its exact m/r values and errors; the stage counts;
and the negative-mass planets. Any disagreement stops the run before outputs are written.

## Measurement uncertainties

**Documented convention (data).** The online VizieR metadata for J/ApJ/825/19
(https://vizier.cfa.harvard.edu/viz-bin/VizieR-3?-source=J%2FApJ%2F825%2F19) describes ordinary
`e_Mobs` and `e_Robs` values as **1σ uncertainties**. The documented exceptions are rows
flagged by notes 4–6, which contain upper-limit information. Note 4 identifies cases where
`e_Mobs` contains a 2σ upper limit rather than a measurement standard deviation, and notes 5 and
6 explain how the corresponding upper limits were obtained. Those rows are excluded. The paper's
Table 2 notes are consistent with this.

The metadata page was consulted online by the team on 2026-11-02. A retry from the analysis
machine the same day returned HTTP 502, so no copy is stored. The observations themselves come
from arXiv v2, and the original CDS files were not downloaded or compared. The table gives one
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
| input used | `data/raw/arxiv_wolfgang2016/table2_arxiv_all_rows.json` (all 90 Table 2 rows), delivered with the other files the pipeline needs: `SOURCE.json`, `extract_table2.py`, `table2_original_rows.tex` (the unchanged TeX row block) and three `independent_*.json` checks |

**What the hashes in `data/raw/arxiv_wolfgang2016/SOURCE.json` cover:**

- `output_sha256`: the **five data files** `table2_arxiv_all_rows.json`,
  `table2_original_rows.tex`, `independent_selected_sample.json`,
  `independent_selection_audit.json` and `independent_count_check.json`.
- `extraction_script_sha256`: `extract_table2.py`.
- Separately, `source_archive_sha256` and `source_member_sha256` cover the original arXiv
  archive and the full TeX member. Neither is in the package.
- `SOURCE.json` itself has **no** hash.

**Verification actually performed:**

- **Checksum check, every run:** the five data files and `extract_table2.py` are compared with
  their `SOURCE.json` hashes (`verify_arxiv_package`). A mismatch stops the run.
- **Byte-for-byte copy check:** the package was supplied as nine files. Two of them were
  accompanying text notes that no code reads and no checksum covers; they are not delivered
  here. On 2026-11-02, `diff -r` showed that the
  full nine-file copy was identical to the supplied package. On 2026-11-03, `cmp` showed that the
  seven delivered files are identical to their supplied originals. This shows the copy is
  faithful. It does not authenticate `SOURCE.json`, which has no hash.
- **Re-extraction check, 2026-11-02 and 2026-11-03:** the archive was downloaded from arXiv and
  its SHA-256 matched `source_archive_sha256`. Rerunning `extract_table2.py` recomputed the
  member hash, which matched `source_member_sha256`, and reproduced all five data files
  byte-for-byte. On 2026-11-03 this was done with the exact commands under
  [Reproducing](#reproducing). This check is not part of pipeline runs.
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
not touch the original arXiv source. It verifies the checksums, selects, validates, compares
with the independent checks, then writes `data/processed/planet_sample.csv`,
`data/processed/selection_audit.csv` and `results/figures/mass_radius_observed.pdf`. It also rewrites
**only** the generated block above. Exit code 2 means inputs are missing; exit code 1 means a
check failed. In both cases nothing is written.

`python -m pytest tests` runs the selection-rule tests (artificial fixtures, written to
temporary folders) and the real-data checks. It writes nothing in the repository.

**Repeating the extraction itself** is optional and needs network access and Python ≥ 3.10.
Write the output outside the repository so the download is never committed:

```bash
python -I data/raw/arxiv_wolfgang2016/extract_table2.py --output-dir ../wolfgang_repro
cmp ../wolfgang_repro/table2_arxiv_all_rows.json data/raw/arxiv_wolfgang2016/table2_arxiv_all_rows.json
```

The script downloads `https://arxiv.org/src/1504.07557v2` and stops unless its SHA-256 equals
`source_archive_sha256`. It reads only `MRpdf_accepted.tex` and rewrites the five data files;
compare all five with `cmp`.

## Not done

**CDS comparison not performed.** The VizieR J/ApJ/825/19 files (`ReadMe`, `table2.dat`,
`refs.dat`) were never downloaded: on 2026-11-02 CDS timed out and the Harvard mirror returned
HTTP 502. The CDS input route is implemented (`--source cds`, provenance written to
`data/raw/PROVENANCE.json` on download) but tested on artificial fixtures only. When the files are
available, run it and compare the resulting sample with the arXiv-based one.
