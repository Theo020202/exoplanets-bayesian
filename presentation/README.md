# Presentation sources (Mariasole)

Mariasole's part of the group presentation of 9 December 2026: five slides, six backup
slides (M1–M6) and the numbers they use. The full team presentation lives in Overleaf; only these
sources are kept here, so that Mariasole's slides can be reproduced and compiled from the
repository.

| file | content | where it goes in Overleaf |
|---|---|---|
| `talks/mariasole.tex` | the five slides, with the TikZ workflow (slide 2) and the selection diagram (slide 3) | replaces `talks/mariasole.tex` |
| `talks/mariasole_backup.tex` | backup slides M1–M6 (selection, simulation and radius prior, initial seed-42 trial, campaign inclusion, precision, flagged fits), between `BEGIN`/`END Mariasole backup` markers | pasted under `% ---- Mariasole` in `talks/backup.tex` |
| `values_mariasole.tex` | every number on these slides as an `\ms…` macro, between `BEGIN`/`END Mariasole values` markers | pasted under `% ---- Mariasole` in `values.tex` |
| `preview_mariasole.tex` | stand-alone preview: the team preamble from `main.tex` with these files | not used in Overleaf |

All names defined here start with `ms` (`\msNSelected`, `\msMtrue`, TikZ style `msbox`, …), so
nothing clashes with the other talks, and nothing defined later (e.g. in `talks/theo.tex`) is
used. The slides need only the packages and TikZ libraries already loaded in `main.tex`.

## Which copy to edit

**Edit the repository copy**, then copy it to Overleaf. The repository is versioned, and the
numbers and figures come from it. If something was changed in Overleaf (e.g. during a
rehearsal), copy it back here before the next change.

## Figures

The figures are written to `results/figures/` and uploaded to Overleaf's `figures/Mariasole/`
under the **same file names**. The slides include them as `\msfigdir <name>`: `\msfigdir` is
`Mariasole/` (set in `talks/mariasole.tex`) and empty in `preview_mariasole.tex`, which reads
`../results/figures/` directly.

| figure | used on | made by |
|---|---|---|
| `mass_radius_observed_slide.pdf` | slide 1 | `python scripts/09_presentation_figures.py` |
| `synthetic_reference_data.pdf` | slide 4 | same |
| `recovery_campaign_errors.pdf` | slide 5 | same, or `--only campaign` |
| `recovery_campaign_inclusion.pdf` | backup M4 | same, or `--only campaign` |
| `recovery_campaign_widths.pdf` | backup M5 | same, or `--only campaign` |
| `recovery_initial_posteriors_slide.pdf` | not used since the campaign (kept in Overleaf) | same |

Script 09 does no fitting. It reads `data/processed/planet_sample.csv`, the three files in
`data/simulated/`, the saved posterior of the initial trial (`results/traces/recovery_initial.nc`,
ignored by Git; recreate it with `python scripts/08_parameter_recovery.py`, about 10 s) with
`results/recovery_initial_summary.csv`, and the campaign summaries
`results/recovery_campaign/summary_*.csv` (from `python scripts/10_recovery_campaign.py`, about
18 min). `--only campaign` needs only those summaries, not the campaign traces.

## Updating Overleaf

From the repository root, with `OVERLEAF` the folder of the downloaded Overleaf project:

1. Run `python scripts/09_presentation_figures.py` and upload the PDFs listed above to
   `figures/Mariasole/`. Other figures there are left alone.
2. Replace `talks/mariasole.tex` with `presentation/talks/mariasole.tex`.
3. In `values.tex` and `talks/backup.tex`, replace everything between the `BEGIN` and `END
   Mariasole` markers with `values_mariasole.tex` and `talks/mariasole_backup.tex`. The first
   time, paste them under the `% ---- Mariasole` line. Leave the other blocks unchanged.
4. Check that the copies agree. No output means they do:

```bash
diff "$OVERLEAF/talks/mariasole.tex" presentation/talks/mariasole.tex
diff <(sed -n '/BEGIN Mariasole values/,/END Mariasole values/p' "$OVERLEAF/values.tex") presentation/values_mariasole.tex
diff <(sed -n '/BEGIN Mariasole backup/,/END Mariasole backup/p' "$OVERLEAF/talks/backup.tex") presentation/talks/mariasole_backup.tex
for f in mass_radius_observed_slide synthetic_reference_data recovery_initial_posteriors_slide \
         recovery_campaign_errors recovery_campaign_inclusion recovery_campaign_widths; do
  cmp "$OVERLEAF/figures/Mariasole/$f.pdf" "results/figures/$f.pdf"; done
```

## Compiling

- **Full presentation:** in Overleaf (pdfLaTeX, the default; `main.tex` also supports XeLaTeX).
  As of 2026-12-07 it does not compile cleanly because `talks/eleni.tex` includes
  `figures/Eleni/trace_scatter_model.pdf`, which no longer exists (it was split into
  `trace_scatter_model_alpha_gamma.pdf` and `trace_scatter_model_sigma.pdf`); Mariasole's part is not affected.
- **Mariasole's part only, from the repository:** in this folder run
  `latexmk -pdf -outdir=build preview_mariasole.tex`, or
  `tectonic -o build preview_mariasole.tex` (create `build/` first). This needs a TeX
  distribution with the Metropolis theme, FiraSans, TikZ and pgfplots. The figures are read
  from `../results/figures/`. `build/` is a temporary folder; do not commit it.

If the preamble of `main.tex` changes, copy it again into `preview_mariasole.tex`; only its
`\graphicspath` differs.
