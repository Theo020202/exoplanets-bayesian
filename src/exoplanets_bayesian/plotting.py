"""Plot functions shared by notebooks and scripts.

Currently: exploratory figures of the observational sample.

Figures for the report are saved to results/figures/.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import pandas as pd

BLUE = "#2a78d6"
ORANGE = "#eb6834"
INK = "#52514e"


def plot_mass_radius(sample: pd.DataFrame, ax=None):
    """Observed mass vs observed radius with 1-sigma error bars, linear axes.

    Every point sits at its measured (r_obs, m_obs): a zero mass lies exactly
    on the dashed M = 0 reference line and a negative mass at its actual
    negative value. Nothing is shifted or clipped. Non-positive estimates get a
    different colour and marker.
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
    ax.set_title("RV baseline planets, Wolfgang et al. (2016): measurements ±1σ", fontsize=10)
    ax.grid(True, color="#e4e3df", lw=0.6, zorder=0)
    ax.spines[["top", "right"]].set_visible(False)
    ax.legend(frameon=False, fontsize=9, loc="upper left")
    return ax
