# Presentation sources (Mariasole)

Mariasole's part of the group presentation of 9 December 2026: five slides, six backup
slides (M1, M2, M4–M7) and the numbers they use. The full team presentation lives in Overleaf; only these
sources are kept here, so that Mariasole's slides can be reproduced and compiled from the
repository.

| file | content | where it goes in Overleaf |
|---|---|---|
| `talks/mariasole.tex` | the five slides, with the TikZ workflow (slide 2) and the selection diagram (slide 3) | replaces `talks/mariasole.tex` |
| `talks/mariasole_backup.tex` | backup slides M1, M2, M4–M7 (selection; simulation and radius prior; final campaign: inclusion, precision, fits/flags/filtering and the initialisation fix, offsets and untested hypotheses), between `BEGIN`/`END Mariasole backup` markers | pasted under `% ---- Mariasole` in `talks/backup.tex` |
| `values_mariasole.tex` | every number on these slides as an `\ms…` macro, between `BEGIN`/`END Mariasole values` markers | pasted under `% ---- Mariasole` in `values.tex` |
| `preview_mariasole.tex` | stand-alone preview: the team preamble from `main.tex` with these files | not used in Overleaf |

All names defined here start with `ms` (`\msNSelected`, `\msMtrue`, TikZ style `msbox`, …), so
nothing clashes with the other talks, and nothing defined later (e.g. in `talks/theo.tex`) is
used. The slides need only the packages and TikZ libraries already loaded in `main.tex`.
`talks/mariasole.tex` (the approved Overleaf version) also carries `\providecommand` fallbacks for
the numbers it shows and `\renewcommand`s for the final campaign counts (900, 865, 35, 291 and the
γ widths); they repeat the values in `values_mariasole.tex`, so both files must be updated together.

## Which copy to edit

**Edit the repository copy**, then copy it to Overleaf. The repository is versioned, and the
numbers and figures come from it. If something was changed in Overleaf (e.g. during a
rehearsal), copy it back here before the next change.

## Figures

The figures are written to `results/figures/` and uploaded to Overleaf's `figures/Mariasole/`
under the **same file names**. The slides include them as `\msfigdir <name>`: `\msfigdir` is
`Mariasole/` (set in `talks/mariasole.tex`) and empty in `preview_mariasole.tex`, which reads
`../results/figures/` directly.

The slides use the `*_talk` figures: drawn at the size they appear on the 16 cm × 9 cm slide, with
9–10 pt text, and included without scaling. They carry no notes; the slide text explains them.

| figure | used on | made by |
|---|---|---|
| `mass_radius_observed_talk.pdf` | slide 1 | `python scripts/09_presentation_figures.py --only talk` |
| `synthetic_truth_talk.pdf`, `synthetic_observations_talk.pdf` | slide 4 | same |
| `recovery_campaign_300_errors_talk.pdf` | slide 5 (stage 2) | `python scripts/09_presentation_figures.py --only final` |
| `recovery_campaign_300_inclusion_talk.pdf` | backup M4 | same |
| `recovery_campaign_300_widths_talk.pdf` | backup M5 | same |

These six are the only figures the slides use. `--only talk` reads `data/processed/planet_sample.csv`
and the stored seed-42 reference dataset in `data/simulated/` (hash-checked); `--only final` reads
only `results/recovery_final/summary_acceptable.csv` and `summary_completed.csv` (the final
campaign, `python scripts/10_recovery_campaign.py`); no traces, no fitting. Script 09 makes no
other figures.

**Removed backups.** M3 (the single seed-42 trial) and M8 (the first 30-replicate campaign) were
removed on 2026-12-08 together with their superseded outputs; the remaining frames keep their
numbers. If Overleaf still contains them, replacing the backup block (step 3) removes them.

### Reproducing every visual

All six PDFs come from one entry point, from the repository root (no fitting, no traces):

```bash
python scripts/09_presentation_figures.py              # all six (= --only talk, then --only final)
python scripts/09_presentation_figures.py --out-dir /tmp/figcheck   # same, written elsewhere for comparison
```

| visual | used on | code | inputs | output |
|---|---|---|---|---|
| observed mass–radius figure | slide 1 | script 09 `talk_figures` → `plotting.plot_mass_radius` (with `TALK_RC`) | `data/processed/planet_sample.csv` | `results/figures/mass_radius_observed_talk.pdf` |
| true synthetic planets | slide 4, left | script 09 `talk_figures` → `plotting.plot_synthetic_panel(..., "truth")` | `data/simulated/synthetic_truth.csv`, `synthetic_observations.csv`, `synthetic_config.json` (hashes checked) | `results/figures/synthetic_truth_talk.pdf` |
| observed synthetic planets | slide 4, right | same, `panel="observations"` | same | `results/figures/synthetic_observations_talk.pdf` |
| mean error per scenario | slide 5, stage 2 | script 09 `final_figures` → `plotting.plot_campaign300_errors_talk` | `results/recovery_final/summary_acceptable.csv` | `results/figures/recovery_campaign_300_errors_talk.pdf` |
| interval inclusion | backup M4 | `final_figures` → `plotting.plot_campaign300_inclusion_talk` | `results/recovery_final/summary_acceptable.csv`, `summary_completed.csv` | `results/figures/recovery_campaign_300_inclusion_talk.pdf` |
| interval width | backup M5 | `final_figures` → `plotting.plot_campaign300_widths_talk` | same | `results/figures/recovery_campaign_300_widths_talk.pdf` |
| workflow diagram | slide 2 | TikZ in `talks/mariasole.tex` | none (fixed text) | compiled with the slides |
| selection counts 90 → 62 → 51 → 42 | slide 3 | TikZ in `talks/mariasole.tex` | `\msN…` macros in `values_mariasole.tex` (from `data/processed/selection_audit.csv`) | compiled with the slides |
| radius distribution vs model prior | backup M2 | PGFPlots in `talks/mariasole_backup.tex` (analytic curves) | constants: log-uniform 1–4 R⊕ (`synthetic_config.json`), Normal(ln 2, 0.5) (`models.PRIORS`) | compiled with the slides |

The diagrams and all tables are LaTeX, not images: they are reproduced by compiling the slides
(`tectonic -o build preview_mariasole.tex` in this folder, or in Overleaf). Table numbers are
`\ms…` macros in `values_mariasole.tex`, whose comments name their source files (selection audit,
`data/simulated/`, `results/recovery_final/`).

**Stages.** Slides 1–4 are static. Slide 5 has three stages within one frame (design, recovery
figure, interpretation and limits), so it keeps one slide number.

## Updating Overleaf

From the repository root, with `OVERLEAF` the folder of the downloaded Overleaf project:

1. Run `python scripts/09_presentation_figures.py --only talk` and `--only final`, and upload the
   six PDFs listed above to `figures/Mariasole/`. Other teams' figures are left alone.
2. Replace the content of Mariasole's talk file (`talks/mariasole.tex`, or whatever name it has in
   Overleaf; `main.tex` inputs it) with `presentation/talks/mariasole.tex`. Do not rename files.
3. In `values.tex` and `talks/backup.tex`, replace everything between the `BEGIN` and `END
   Mariasole` markers with `values_mariasole.tex` and `talks/mariasole_backup.tex`. The first
   time, paste them under the `% ---- Mariasole` line. Leave the other blocks unchanged.
4. Check that the copies agree. No output means they do:

```bash
diff "$OVERLEAF/talks/mariasole.tex" presentation/talks/mariasole.tex
diff <(sed -n '/BEGIN Mariasole values/,/END Mariasole values/p' "$OVERLEAF/values.tex") presentation/values_mariasole.tex
diff <(sed -n '/BEGIN Mariasole backup/,/END Mariasole backup/p' "$OVERLEAF/talks/backup.tex") presentation/talks/mariasole_backup.tex
for f in mass_radius_observed_talk synthetic_truth_talk synthetic_observations_talk \
         recovery_campaign_300_errors_talk recovery_campaign_300_inclusion_talk recovery_campaign_300_widths_talk; do
  cmp "$OVERLEAF/figures/Mariasole/$f.pdf" "results/figures/$f.pdf"; done
```

## Compiling

- **Full presentation:** in Overleaf (pdfLaTeX, the default; `main.tex` also supports XeLaTeX).
  As of 2026-12-08 the local copy still does not compile cleanly because `talks/eleni.tex` includes
  `figures/Eleni/trace_scatter_model.pdf`, which no longer exists (it was split into
  `trace_scatter_model_alpha_gamma.pdf` and `trace_scatter_model_sigma.pdf`); Mariasole's part is not affected.
- **Mariasole's part only, from the repository:** in this folder run
  `latexmk -pdf -outdir=build preview_mariasole.tex`, or
  `tectonic -o build preview_mariasole.tex` (create `build/` first). This needs a TeX
  distribution with the Metropolis theme, FiraSans, TikZ and pgfplots. The figures are read
  from `../results/figures/`. `build/` is a temporary folder; do not commit it.

If the preamble of `main.tex` changes, copy it again into `preview_mariasole.tex`; only its
`\graphicspath` differs.
