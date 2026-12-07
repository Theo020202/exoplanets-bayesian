"""Plot functions shared by notebooks and scripts.

Currently: exploratory figures of the observational sample, the synthetic
reference dataset and the parameter-recovery figure for simulated data.

Figures for the report are saved to results/figures/.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

BLUE = "#2a78d6"
ORANGE = "#eb6834"
INK = "#52514e"
GRID = "#e4e3df"


OBS_TITLE = "RV baseline planets, Wolfgang et al. (2016): measurements ±1σ"


def plot_mass_radius(sample: pd.DataFrame, ax=None, title: str | None = OBS_TITLE):
    """Observed mass vs observed radius with 1-sigma error bars, linear axes.

    Every point sits at its measured (r_obs, m_obs): a zero mass lies exactly
    on the dashed M = 0 reference line and a negative mass at its actual
    negative value. Nothing is shifted or clipped. Non-positive estimates get a
    different colour and marker. ``title=None`` omits the title (slide version:
    the slide title says what the figure shows).
    """
    if ax is None:
        _, ax = plt.subplots(figsize=(6.4, 4.6), constrained_layout=True)
    nonpos = sample["m_obs"] <= 0
    for mask, color, marker, label in (
        (~nonpos, BLUE, "o", rf"$M_\mathrm{{obs}} > 0$ (n = {int((~nonpos).sum())})"),
        (nonpos, ORANGE, "s", rf"$M_\mathrm{{obs}} \leq 0$ (n = {int(nonpos.sum())})"),
    ):
        if mask.any():
            d = sample[mask]
            ax.errorbar(
                d["r_obs"], d["m_obs"], xerr=d["r_err"], yerr=d["m_err"],
                fmt=marker, ms=5, color=color, ecolor=color, elinewidth=1,
                capsize=0, alpha=0.9, label=label, zorder=3,
            )
    ax.axhline(0, color=INK, lw=0.8, ls="--", zorder=1)
    ax.set_xlabel(r"Observed radius $R_\mathrm{obs}$ [$R_\oplus$]")
    ax.set_ylabel(r"Observed mass $M_\mathrm{obs}$ [$M_\oplus$]")
    if title:
        ax.set_title(title, fontsize=10)
    ax.grid(True, color="#e4e3df", lw=0.6, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    return ax


def _legend_points() -> float:
    """rcParams["legend.fontsize"] in points (it may be a name such as "medium")."""
    from matplotlib.font_manager import FontProperties

    return FontProperties(size=plt.rcParams["legend.fontsize"]).get_size_in_points()


RECOVERY_LABELS = {"alpha": r"$\alpha$", "gamma": r"$\gamma$", "sigma": r"$\sigma$"}


def plot_recovery_posteriors(idata, summary: pd.DataFrame, level: float = 0.9,
                             figsize=(9.0, 3.0), label: str | None = None):
    """One panel per parameter: posterior histogram (model, orange), its equal-tailed
    ``level`` credible interval (shaded) and the generating value (dashed, dark grey).

    ``summary`` is the table of :func:`exoplanets_bayesian.validation.recovery_summary`
    (or the saved CSV); the shaded interval is taken from it, not recomputed. The interval
    is a credible interval for the parameter, not a predictive interval for planet masses.
    ``label``: optional text at the top left of the figure, e.g. what data were fitted.
    """
    rows = summary.set_index("parameter")
    lo_col, hi_col = [c for c in summary.columns if c.startswith("q")][:2]
    fig, axes = plt.subplots(1, len(rows), figsize=figsize, constrained_layout=True)
    if label:
        fig.suptitle(label, x=0.01, ha="left", fontsize=_legend_points(), color=INK)
    for ax, (name, row) in zip(np.atleast_1d(axes), rows.iterrows()):
        draws = idata.posterior[name].values.ravel()
        ax.hist(draws, bins=50, density=True, color=ORANGE, alpha=0.75, zorder=2)
        ax.axvspan(row[lo_col], row[hi_col], color=ORANGE, alpha=0.15, lw=0, zorder=1,
                   label=f"{level:.0%} credible interval")
        ax.axvline(row["true"], color=INK, ls="--", lw=1.5, zorder=3, label="true value")
        ax.set_xlabel(RECOVERY_LABELS.get(name, name))
        ax.set_yticks([])
        ax.grid(True, axis="x", color=GRID, lw=0.6, zorder=0)
        ax.set_axisbelow(True)
        ax.spines[["top", "right", "left"]].set_visible(False)
    # legend in its own row above the panels, so it never covers a histogram
    handles, labels = np.atleast_1d(axes)[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="outside upper right", ncol=2, frameon=False)
    return fig


def plot_synthetic_reference(obs: pd.DataFrame, truth: pd.DataFrame, params: dict,
                             r_bounds: tuple[float, float], level: float = 0.9, figsize=(7.0, 3.0)):
    """Synthetic reference dataset in two panels with shared, linear axes.

    Left: the true planets (dark grey) and the generating relation (orange): the
    conditional median exp(alpha) R^gamma and the central ``level`` band of the true
    masses at fixed radius implied by the intrinsic scatter sigma in ln M,
    exp(alpha + gamma ln R +- z sigma) with z the standard-normal quantile. Dotted lines
    mark the bounds of the true radii.
    Right: what is observed, i.e. the same planets with Gaussian measurement noise in
    linear mass and radius, +-1 sigma error bars (blue). Every observation is drawn as
    it is, including negative masses and radii outside the true-radius bounds; the
    median relation is repeated for reference.

    ``params`` holds alpha, gamma, sigma (e.g. ``load_synthetic_config()["parameters"]``).
    """
    from scipy.stats import norm

    alpha, gamma, sigma = params["alpha"], params["gamma"], params["sigma"]
    z = norm.ppf(0.5 + level / 2)
    lo_r = min(r_bounds[0], obs["r_obs"].min()) * 0.95
    hi_r = max(r_bounds[1], obs["r_obs"].max()) * 1.02
    r = np.linspace(lo_r, hi_r, 200)
    median = np.exp(alpha + gamma * np.log(r))

    fig, (ax_t, ax_o) = plt.subplots(1, 2, figsize=figsize, sharex=True, sharey=True, constrained_layout=True)
    for ax in (ax_t, ax_o):
        ax.plot(r, median, color=ORANGE, lw=2, zorder=3,
                label=r"median $e^{\alpha} R^{\gamma}$" if ax is ax_t else "same median")
        ax.axhline(0, color=INK, lw=0.8, ls="--", zorder=1)
        ax.grid(True, color=GRID, lw=0.6, zorder=0)
        ax.set_axisbelow(True)
        ax.spines[["top", "right"]].set_visible(False)
        ax.set_xlabel(r"Radius [$R_\oplus$]")
    ax_t.fill_between(r, median * np.exp(-z * sigma), median * np.exp(z * sigma), color=ORANGE, alpha=0.18,
                      lw=0, zorder=2, label=rf"{level:.0%} of true masses at fixed $R$" "\n" r"(intrinsic scatter $\sigma$ in $\ln M$)")
    for b in r_bounds:
        ax_t.axvline(b, color=INK, lw=0.8, ls=":", zorder=1)
    ax_t.plot(truth["r_true"], truth["m_true"], "o", ms=4, color=INK, zorder=4, label="true planets")
    ax_o.errorbar(obs["r_obs"], obs["m_obs"], xerr=obs["r_err"], yerr=obs["m_err"], fmt="o", ms=4,
                  color=BLUE, ecolor=BLUE, elinewidth=1, capsize=0, alpha=0.9, zorder=4,
                  label=r"observed $\pm 1\sigma$")
    ax_t.set_ylabel(r"Mass [$M_\oplus$]")
    ax_t.set_title("truth", loc="left", fontsize=_legend_points() + 1)
    ax_o.set_title("observations", loc="left", fontsize=_legend_points() + 1)
    small = _legend_points() - 1
    ax_t.legend(frameon=False, loc="upper left", fontsize=small)
    ax_o.legend(frameon=False, loc="lower right", fontsize=small)  # the empty corner of the data
    return fig


# ---- repeated recovery campaign (from the saved summary tables; no traces needed) ----------

CAMPAIGN_ORDER = ("half", "reference", "double")
CAMPAIGN_SCALE_LABELS = {"half": r"$\times 0.5$", "reference": r"$\times 1$", "double": r"$\times 2$"}
MC_Z = 1.96  # bars: mean +- 1.96 standard errors across the simulated datasets (about 95 %)


def _campaign_axes(summary: pd.DataFrame, figsize):
    params = list(dict.fromkeys(summary["parameter"]))
    fig, axes = plt.subplots(1, len(params), figsize=figsize, constrained_layout=True)
    return fig, np.atleast_1d(axes), params


def _scenario_ticks(ax, summary: pd.DataFrame, show_n: bool = True):
    labels = []
    for s in CAMPAIGN_ORDER:
        n = summary.loc[summary["scenario"] == s, "n_used"]
        labels.append(CAMPAIGN_SCALE_LABELS[s] + (f"\nn={int(n.iloc[0])}" if show_n and len(n) else ""))
    ax.set_xticks(range(len(CAMPAIGN_ORDER)), labels)
    ax.set_xlim(-0.5, len(CAMPAIGN_ORDER) - 0.5)
    ax.grid(True, axis="y", color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)


def _bar_note(fig, text: str):
    fig.suptitle(text, x=0.01, ha="left", fontsize=_legend_points() - 1, color=INK)


def _series(summary: pd.DataFrame, param: str, column: str) -> pd.DataFrame:
    return summary[summary["parameter"] == param].set_index("scenario").loc[list(CAMPAIGN_ORDER)]


def plot_campaign_errors(acceptable: pd.DataFrame, figsize=(7.0, 2.6)):
    """Mean signed error of the posterior mean per uncertainty scenario, one panel per parameter.

    ``acceptable`` is summary_acceptable.csv (scripts/10). Bars: +- 1.96 standard errors of the
    mean over the simulated datasets (finite-replicate uncertainty), not posterior intervals.
    The x labels give each scenario's error scale and the number of fits used (n).
    """
    fig, axes, params = _campaign_axes(acceptable, figsize)
    for ax, p in zip(axes, params):
        d = _series(acceptable, p, "mean_error")
        ax.axhline(0, color=INK, lw=1, ls="--", zorder=1)
        ax.errorbar(range(len(d)), d["mean_error"], yerr=MC_Z * d["se_mean_error"], fmt="o", ms=6, color=ORANGE,
                    ecolor=ORANGE, elinewidth=1.5, capsize=3, zorder=3)
        lim = float(np.max(np.abs(d["mean_error"]) + MC_Z * d["se_mean_error"])) * 1.15
        ax.set_ylim(-lim, lim)
        ax.set_title(RECOVERY_LABELS.get(p, p), fontsize=_legend_points() + 2)
        _scenario_ticks(ax, acceptable)
    axes[0].set_ylabel("mean error\n(posterior mean − true)")
    fig.supxlabel("measurement uncertainty scale (both mass and radius)", fontsize=_legend_points())
    _bar_note(fig, "diagnostically acceptable fits only (n per scenario; all completed fits: backup)\n"
                   "bars: mean ± 1.96 SE across the simulated datasets (not posterior intervals)")
    return fig


def plot_campaign_inclusion(acceptable: pd.DataFrame, completed: pd.DataFrame, level: float = 0.9, figsize=(7.0, 2.7)):
    """How often the equal-tailed ``level`` credible interval contains the true value, k/n.

    Filled orange: diagnostically acceptable fits; open grey: all completed fits. Bars: 95 %
    Wilson intervals for the proportion (finite number of datasets). Dashed: nominal ``level``.
    """
    fig, axes, params = _campaign_axes(acceptable, figsize)
    for ax, p in zip(axes, params):
        ax.axhline(level, color=INK, lw=1, ls="--", zorder=1)
        for table, dx, style in ((acceptable, -0.12, dict(color=ORANGE, mfc=ORANGE)),
                                 (completed, 0.12, dict(color=INK, mfc="white"))):
            d = _series(table, p, "inclusion")
            x = np.arange(len(d)) + dx
            ax.errorbar(x, d["inclusion"], yerr=[d["inclusion"] - d["wilson_low"], d["wilson_high"] - d["inclusion"]],
                        fmt="o", ms=5, capsize=2, elinewidth=1.2, ecolor=style["color"], zorder=3, **style)
            row = 0.645 if table is acceptable else 0.61  # counts in two rows, one per set of fits
            for xi, (k, n) in zip(np.arange(len(d)), zip(d["inside"], d["n_used"])):
                ax.annotate(f"{int(k)}/{int(n)}", (xi, row), ha="center", fontsize=_legend_points() - 2,
                            color=style["color"])
        ax.set_ylim(0.59, 1.03)
        ax.set_title(RECOVERY_LABELS.get(p, p), fontsize=_legend_points() + 2)
        _scenario_ticks(ax, acceptable, show_n=False)
    axes[0].set_ylabel(f"share of {level:.0%} credible\nintervals containing truth")
    handles = [plt.Line2D([], [], marker="o", ls="", color=ORANGE, label="acceptable fits"),
               plt.Line2D([], [], marker="o", ls="", color=INK, mfc="white", label="all completed fits"),
               plt.Line2D([], [], color=INK, ls="--", label=f"nominal {level:.0%}")]
    fig.legend(handles=handles, loc="outside upper right", ncol=3, frameon=False)
    fig.supxlabel("measurement uncertainty scale  ·  bars: 95 % Wilson intervals (finite number of datasets)",
                  fontsize=_legend_points() - 1)
    return fig


def plot_campaign_widths(acceptable: pd.DataFrame, completed: pd.DataFrame, level: float = 0.9, figsize=(7.0, 2.6)):
    """Mean width of the ``level`` credible intervals per scenario; bars +- 1.96 SE over datasets."""
    fig, axes, params = _campaign_axes(acceptable, figsize)
    for ax, p in zip(axes, params):
        for table, dx, style in ((acceptable, -0.12, dict(color=ORANGE, mfc=ORANGE)),
                                 (completed, 0.12, dict(color=INK, mfc="white"))):
            d = _series(table, p, "mean_width")
            ax.errorbar(np.arange(len(d)) + dx, d["mean_width"], yerr=MC_Z * d["se_mean_width"], fmt="o", ms=5,
                        capsize=2, elinewidth=1.2, ecolor=style["color"], zorder=3, **style)
        ax.set_ylim(0, None)
        ax.set_title(RECOVERY_LABELS.get(p, p), fontsize=_legend_points() + 2)
        _scenario_ticks(ax, acceptable, show_n=False)
    axes[0].set_ylabel(f"mean width of {level:.0%}\ncredible interval")
    handles = [plt.Line2D([], [], marker="o", ls="", color=ORANGE, label="acceptable fits"),
               plt.Line2D([], [], marker="o", ls="", color=INK, mfc="white", label="all completed fits")]
    fig.legend(handles=handles, loc="outside upper right", ncol=2, frameon=False)
    fig.supxlabel("measurement uncertainty scale  ·  bars: mean ± 1.96 SE across the simulated datasets",
                  fontsize=_legend_points() - 1)
    return fig
