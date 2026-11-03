"""Prepare the observational planet sample (WP1, first milestone).

Run from the repository root:

    python scripts/01_prepare_observational_data.py                 # arXiv Table 2 route (default)
    python scripts/01_prepare_observational_data.py --source cds    # CDS route, reuse/download raw files
    python scripts/01_prepare_observational_data.py --source cds --offline   # CDS, no network
    python scripts/01_prepare_observational_data.py --source cds --refresh   # CDS, re-download

Input routes (selection, validation, outputs are identical code):
  arxiv  data/raw/arxiv_wolfgang2016/: Table 2 extracted from the original
         arXiv v2 source of Wolfgang, Rogers & Ford (2016). The six files hashed
         in its SOURCE.json (five data files and extract_table2.py) are checked,
         and the selection is compared with the package's independent checks;
         any disagreement stops the run.
  cds    data/raw/{ReadMe,table2.dat,refs.dat}: VizieR J/ApJ/825/19, with
         provenance in data/raw/PROVENANCE.json and a layout check against ReadMe.

Writes data/processed/planet_sample.csv, data/processed/selection_audit.csv and
results/figures/mass_radius_observed.pdf, and rewrites only the generated
sample-summary block between the markers in data/README.md (the rest of that
file is left untouched; the run stops if the markers are missing).

Exit code 2 means the raw inputs are missing; the message says how to supply them.
Exit code 1 means a consistency check failed; no outputs are written in either case.
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

from exoplanets_bayesian import data  # noqa: E402
from exoplanets_bayesian.plotting import plot_mass_radius  # noqa: E402

EXPECTED_N = 42  # stated in the proposal; checked, never enforced
README_PATH = ROOT / "data" / "README.md"
BEGIN = "<!-- BEGIN GENERATED SAMPLE SUMMARY: written by scripts/01_prepare_observational_data.py, do not edit -->"
END = "<!-- END GENERATED SAMPLE SUMMARY -->"


def check_markers(text: str) -> None:
    if text.count(BEGIN) != 1 or text.count(END) != 1 or text.index(BEGIN) > text.index(END):
        raise ValueError(f"the README must contain the marker lines exactly once, in order:\n  {BEGIN}\n  {END}")


def replace_generated_block(text: str, block: str) -> str:
    """Return ``text`` with everything between the markers replaced by ``block``."""
    check_markers(text)
    head, rest = text.split(BEGIN)
    _, tail = rest.split(END)
    return f"{head}{BEGIN}\n{block.strip()}\n{END}{tail}"


def render_summary(s: dict, route: str, independent_ok: bool | None) -> str:
    def rng(r):
        return "n/a" if r is None else f"{r[0]:g} to {r[1]:g}"

    def med(x):
        return "n/a" if x is None else f"{x:.4g}"

    lines = []
    if s["n_unresolved"]:
        lines += ["**PROVISIONAL**: some source rows are unresolved; see `data/processed/selection_audit.csv`.", ""]
    lines += [
        f"Input route: `{route}`."
        + {True: " Independent arXiv checks: all agree.", False: " Independent arXiv checks: FAILED.", None: ""}[independent_ok],
        "",
        "| step | rows |",
        "|---|---|",
        f"| source table rows | {s['n_catalogue_rows']} |",
        f"| with note 0 (RV baseline) | {s['n_rv_baseline']} |",
        f"| … and {data.RADIUS_MIN:g} ≤ r_obs ≤ {data.RADIUS_MAX:g} R⊕ | {s['n_baseline_in_radius_range']} |",
        f"| **selected** | **{s['n_selected']}** (proposal: {EXPECTED_N}"
        + (", matches)" if s["n_selected"] == EXPECTED_N else ", DIFFERS: see audit)") + " |",
        f"| unresolved | {s['n_unresolved']} |",
        "",
        "| selected sample | min to max | median |",
        "|---|---|---|",
        f"| m_obs [M⊕] | {rng(s['m_obs_range'])} | |",
        f"| m_err [M⊕] | {rng(s['m_err_range'])} | {med(s['m_err_median'])} |",
        f"| r_obs [R⊕] | {rng(s['r_obs_range'])} | |",
        f"| r_err [R⊕] | {rng(s['r_err_range'])} | {med(s['r_err_median'])} |",
        "",
        f"Retained negative mass estimates: {s['n_negative_mass']}; zero mass estimates: {s['n_zero_mass']}.",
        "",
        "| source_row | name | m_obs [M⊕] | m_err [M⊕] | r_obs [R⊕] | r_err [R⊕] |",
        "|---|---|---|---|---|---|",
    ]
    lines += [
        f"| {r['source_row']} | {r['name']} | {r['m_obs']:g} | {r['m_err']:g} | {r['r_obs']:g} | {r['r_err']:g} |"
        for r in s["negative_mass_rows"]
    ] or ["| – | none | | | | |"]
    lines += ["", "Rows exactly on a radius boundary:", "", "| source_row | name | r_obs [R⊕] | status | reason |", "|---|---|---|---|---|"]
    lines += [
        f"| {r['source_row']} | {r['name']} | {r['r_obs']:g} | {r['status']} | {r['reason'] or '–'} |"
        for r in s["radius_boundary_rows"]
    ] or ["| – | none | | | |"]
    lines += ["", "Rows not included (first failing rule):", "", "| status: reason | rows |", "|---|---|"]
    lines += [f"| {k} | {v} |" for k, v in s["non_included_by_reason"].items()]
    return "\n".join(lines)


def load_arxiv(args) -> tuple:
    data.verify_arxiv_package(args.arxiv_dir)
    return data.read_arxiv_table2(args.arxiv_dir / data.ARXIV_TABLE), {}


def load_cds(args) -> tuple:
    data.ensure_raw_files(args.raw_dir, refresh=args.refresh, offline=args.offline, timeout=args.timeout)
    problems = data.check_readme_layout(args.raw_dir / "ReadMe")
    if problems:
        raise AssertionError("table2.dat layout in the code does not match the ReadMe:\n  - " + "\n  - ".join(problems))
    return data.read_table2(args.raw_dir / "table2.dat"), data.read_refs(args.raw_dir / "refs.dat")


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--source", choices=("arxiv", "cds"), default="arxiv", help="input route (default: arxiv)")
    ap.add_argument("--arxiv-dir", type=Path, default=data.ARXIV_DIR)
    ap.add_argument("--raw-dir", type=Path, default=data.RAW_DIR, help="CDS raw-file directory")
    ap.add_argument("--processed-dir", type=Path, default=data.PROCESSED_DIR)
    ap.add_argument("--results-dir", type=Path, default=ROOT / "results")
    ap.add_argument("--readme", type=Path, default=README_PATH, help="README holding the generated summary block")
    ap.add_argument("--refresh", action="store_true", help="CDS: re-download the raw files")
    ap.add_argument("--offline", action="store_true", help="CDS: do not attempt any download")
    ap.add_argument("--timeout", type=float, default=20.0, help="CDS: seconds per download attempt")
    args = ap.parse_args(argv)

    try:
        readme_text = args.readme.read_text(encoding="utf-8")
        check_markers(readme_text)
        table, refs = (load_arxiv if args.source == "arxiv" else load_cds)(args)
    except data.RawDataUnavailable as exc:
        print(f"ERROR: {exc}\nNo outputs were written.", file=sys.stderr)
        return 2
    except (AssertionError, ValueError, FileNotFoundError) as exc:
        print(f"ERROR: {exc}\nNo outputs were written.", file=sys.stderr)
        return 1

    sample, audit = data.select_sample(table, refs)
    data.validate_sample(sample)
    if len(audit) != len(table) or set(audit["source_row"]) != set(table["source_row"]):
        raise AssertionError("audit does not cover every source row")

    independent_ok = None
    if args.source == "arxiv":
        problems = data.compare_with_independent_checks(sample, audit, args.arxiv_dir)
        if problems:
            print("ERROR: selection disagrees with the independent arXiv checks:", file=sys.stderr)
            for p in problems:
                print(f"  - {p}", file=sys.stderr)
            print("No outputs were written.", file=sys.stderr)
            return 1
        independent_ok = True

    args.processed_dir.mkdir(parents=True, exist_ok=True)
    sample.to_csv(args.processed_dir / "planet_sample.csv", index=False)
    audit.to_csv(args.processed_dir / "selection_audit.csv", index=False)

    s = data.summarise(sample, audit)
    block = render_summary(s, args.source, independent_ok)
    args.readme.write_text(replace_generated_block(readme_text, block), encoding="utf-8")

    fig_dir = args.results_dir / "figures"
    fig_dir.mkdir(parents=True, exist_ok=True)
    ax = plot_mass_radius(sample)
    if s["n_unresolved"]:
        ax.text(0.99, 0.02, "PROVISIONAL SAMPLE", transform=ax.transAxes, ha="right", fontsize=8, color="#e34948")
    ax.figure.savefig(fig_dir / "mass_radius_observed.pdf", dpi=200, metadata={"CreationDate": None})
    plt.close(ax.figure)

    print(block)
    return 0


if __name__ == "__main__":
    sys.exit(main())
