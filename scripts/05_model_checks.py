"""Model checks of both mass-radius models: convergence, posterior predictive check, sensitivity, literature.

Run from the repository root (about 10 minutes; about 1 minute without the
sensitivity analysis, which fits the model 16 more times):

    python scripts/05_model_checks.py
    python scripts/05_model_checks.py --no-sensitivity

Fits the model with intrinsic scatter and the model without it to all 42
planets, with the same sampler settings as the cross-validation
(scripts/04_cross_validate_models.py), and then

1. checks the convergence: divergences, R-hat and the effective sample size
   (ESS). Thresholds and their meaning: src/exoplanets_bayesian/diagnostics.py.
2. runs the posterior predictive check: replicates the observed masses from the
   posterior and compares them with the real data. Method and test statistics:
   src/exoplanets_bayesian/diagnostics.py. Three cases:
       (a) scatter model, same planets      new measurement noise only: checks the
                                            measurement model (passes almost by construction)
       (b) scatter model, new planets       new planets from the population: checks
                                            the relation and the intrinsic scatter
       (b) no-scatter model, new planets    the same without intrinsic scatter
3. checks the sensitivity of the model with scatter to the priors (one prior
   changed at a time) and to the radius range (the sample filtered to narrower
   ranges, fitted with default target_accept=0.95: the smaller samples gave divergences with 0.8 stepsize). 
   Variants and measures: src/exoplanets_bayesian/diagnostics.py.
4. compares our relation with Wolfgang et al. (2016): mean mass and intrinsic
   scatter in M_earth.

All intervals are at the 90% level (LEVEL), as in the rest of the project.

Colours as in the rest of the project: measured data blue, model orange,
reference lines dark grey.

Writes
    results/convergence_summary.csv   R-hat, ESS and Monte Carlo errors of the
                                      population parameters, one row per model
                                      and parameter
    results/convergence_sampler.csv   divergences, tree depth, BFMI and the worst
                                      R-hat / ESS over all variables, one row per model
    results/ppc_p_values.csv          posterior predictive p-values, one row per case
    results/ppc_intervals.csv         90% predictive interval of every planet under (b)
                                      and whether the real mass is inside, per model
    results/sensitivity_priors.csv    posterior, shift, width, convergence and chi2
    results/sensitivity_radius.csv    p-value per prior variant / radius range
    results/wolfgang_comparison.csv   mean mass and scatter at 1-4 R_earth, ours (90%) and theirs
    results/figures/trace_scatter_model_alpha_gamma.pdf   (model with scatter, split in two for slides)
    results/figures/trace_scatter_model_sigma.pdf
    results/figures/trace_no_scatter_model.pdf
    results/figures/ppc_test_statistics.pdf
    results/figures/ppc_mass_distribution.pdf
    results/figures/ppc_intervals.pdf
    results/figures/sensitivity_priors.pdf
    results/figures/sensitivity_radius.pdf
    results/figures/wolfgang_comparison.pdf
"""

from __future__ import annotations

import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

import matplotlib  # noqa: E402

matplotlib.use("Agg")
# slide-ready, as in Theo's scripts/06: small figures with large text, so the text stays
# legible when projected; no figure titles (the slide title says what the figure shows)
matplotlib.rcParams.update({"font.size": 11, "legend.fontsize": 9.5, "axes.titlesize": 11})
import arviz as az  # noqa: E402
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy import stats  # noqa: E402

from exoplanets_bayesian import data, diagnostics, models  # noqa: E402
from exoplanets_bayesian.plotting import BLUE, INK, ORANGE  # noqa: E402

RESULTS = ROOT / "results"
# team colours (plotting.py, Theo's scripts/06): measured data BLUE, model / posterior ORANGE,
# reference lines (literature, reference fit, highlights) INK
GRID = "#e4e3df"

# Population parameters (what the report is about) and the latent per-planet
# variables. The latent ones are checked too: the held-out predictions of the
# cross-validation are built from ln_mass_latent.
MODELS = {
    "scatter": {
        "fit": models.fit_model,
        "params": ["alpha", "gamma", "sigma"],
        "latent": ["ln_radius_latent", "z", "ln_mass_latent"],
        "title": "Model with intrinsic scatter",
    },
    "no_scatter": {
        "fit": models.fit_no_scatter_model,
        "params": ["alpha", "gamma"],
        "latent": ["ln_radius_latent", "ln_mass_latent"],
        "title": "Model without intrinsic scatter",
    },
}

LABELS = {"alpha": r"$\alpha$", "gamma": r"$\gamma$", "sigma": r"$\sigma$"}
LEVEL = 0.9          # level of every interval: HDIs, predictive intervals, Wolfgang comparison
LOG_STATISTICS = ("chi2 around relation",)   # spans orders of magnitude: plotted as log10


def save(fig, name):
    out = RESULTS / "figures" / name
    out.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(out, metadata={"CreationDate": None})
    plt.close(fig)
    print(f"wrote {out.relative_to(ROOT)}")


def tidy(ax, grid_axis="both"):
    """The team look (Theo's scripts/06): light grid, no frame on top and right."""
    ax.grid(True, axis=grid_axis, color=GRID, lw=0.6, zorder=0)
    ax.set_axisbelow(True)
    ax.spines[["top", "right"]].set_visible(False)


# ---------------------------------------------------------------- 1. convergence

def plot_trace(idata, params):
    """Trace plot: left, the posterior density of each chain (x-axis: param); right, the draws in order (x-axis nr. of draw)

    Converged chains overlap on the left, and on the right look chaotic witout trend and no chain stuck.
    Black ticks at the bottom mark divergent draws.
    """
    axes = az.plot_trace(idata, var_names=params, compact=False,
                         figsize=(6.5, 1.7 * len(params)), backend_kwargs={"constrained_layout": True})
    for row, name in zip(axes, params):
        row[0].set_title(f"{LABELS[name]}: posterior per chain")
        row[1].set_title(f"{LABELS[name]}: draws in order")
    axes[-1, 1].set_xlabel("draw")
    for ax in axes.flat:
        ax.spines[["top", "right"]].set_visible(False)
    return axes[0, 0].figure


def check_convergence(fits, seed):
    """Convergence report, tables and trace plots of every fitted model."""
    summary_rows, sampler_rows = [], []
    for name, idata in fits.items():
        spec = MODELS[name]
        diagnostics.print_report(spec["title"], idata, spec["params"], spec["latent"])

        # R-hat, ESS and Monte Carlo error of the population parameters.
        # mcse_mean ~ sd / sqrt(ess_bulk) is the error of the posterior mean due to
        # the finite number of draws; it must be small compared with sd.
        # round_to="none": the default rounding to 2 decimals hides R-hat values like 1.006.
        table = az.summary(idata, var_names=spec["params"], hdi_prob=LEVEL, round_to="none")
        table = table[["mean", "sd", "hdi_5%", "hdi_95%", "mcse_mean", "mcse_sd",
                       "ess_bulk", "ess_tail", "r_hat"]]
        summary_rows.append(table.rename_axis("parameter").reset_index().assign(model=name))

        # Sampler warnings and the worst R-hat / ESS over all variables
        # (population parameters and the latent per-planet variables).
        everything = spec["params"] + spec["latent"]
        worst = diagnostics.worst_case(idata, everything)
        stats = diagnostics.sampler_stats(idata)
        checks = diagnostics.check_convergence(idata, everything)
        sampler_rows.append({
            "model": name,
            "chains": stats["chains"],
            "draws_per_chain": stats["draws_per_chain"],
            "seed": seed,
            "divergences": stats["divergences"],
            "max_tree_depth": stats["max_tree_depth"],
            "draws_at_max_tree_depth": stats["draws_at_max_tree_depth"],
            "min_bfmi": stats["min_bfmi"],
            "max_r_hat": worst["max_r_hat"].max(),
            "max_r_hat_variable": worst.loc[worst["max_r_hat"].idxmax(), "worst_element"],
            "min_ess_bulk": worst["min_ess_bulk"].min(),
            "min_ess_tail": worst["min_ess_tail"].min(),
            "all_checks_passed": all(checks.values()),
        })

        # model with scatter: alpha, gamma and sigma in two figures (three rows are too tall for a slide)
        groups = [["alpha", "gamma"], ["sigma"]] if "sigma" in spec["params"] else [spec["params"]]
        for group in groups:
            suffix = "" if len(groups) == 1 else "_" + "_".join(group)
            save(plot_trace(idata, group), f"trace_{name}_model{suffix}.pdf")
        print()

    summary = pd.concat(summary_rows, ignore_index=True)
    summary = summary[["model", "parameter"] + [c for c in summary.columns if c not in ("model", "parameter")]]
    summary.round(4).to_csv(RESULTS / "convergence_summary.csv", index=False, lineterminator="\n")
    pd.DataFrame(sampler_rows).round(4).to_csv(RESULTS / "convergence_sampler.csv", index=False, lineterminator="\n")
    print("wrote results/convergence_summary.csv and results/convergence_sampler.csv\n")


# ------------------------------------------------------ 2. posterior predictive check

def plot_mass_distribution(ax, m_rep, m_obs, title, rng, n_lines=100):
    """Density of the 42 masses: 100 replicated data sets (orange) against the real data (blue)."""
    bins = np.linspace(-10, 40, 26)   # 2 Earth masses wide
    centres = (bins[:-1] + bins[1:]) / 2
    for k, i in enumerate(rng.choice(len(m_rep), n_lines, replace=False)): #picks 100 random sets, 4000 would be impossible to see
        ax.plot(centres, np.histogram(m_rep[i], bins, density=True)[0], color=ORANGE, alpha=0.1,
                label="replicated data sets" if k == 0 else None)
    ax.plot(centres, np.histogram(m_obs, bins, density=True)[0], color=BLUE, lw=2, label="real data")
    ax.set_title(title)
    ax.set_xlabel(r"Observed mass [$M_\oplus$]")
    ax.set_yticks([])
    tidy(ax, grid_axis="x")


def plot_test_statistics(axes_row, t_rep, t_obs, p, label, top=False):
    """One panel per statistic: replicated values (orange) and the real value (blue).
    The name of the statistic is written above the top row only."""
    for ax, col in zip(axes_row, diagnostics.STATISTICS):
        rep, obs = t_rep[col].to_numpy(dtype=float), t_obs[col].to_numpy(dtype=float)
        if col in LOG_STATISTICS:
            rep, obs = np.log10(rep), np.log10(obs)
        ax.hist(rep, bins=40, color=ORANGE, alpha=0.6, label="replicated")
        if np.ptp(obs) == 0:     # same value for every draw: a line
            ax.axvline(obs[0], color=BLUE, lw=2, label="real data")
        else:                    # chi2 depends on the parameter draw: a histogram
            ax.hist(obs, bins=40, color=BLUE, alpha=0.5, label="real data")
        name = "log10 chi2" if col in LOG_STATISTICS else col     # short: the full name does not fit
        ax.set_title((f"{name}\n" if top else "") + f"p = {p[col]:.2f}")
        ax.set_yticks([])
        tidy(ax, grid_axis="x")
    axes_row[0].set_ylabel(label)


def plot_intervals(ax, table, title):
    """Predictive interval of each planet's observed mass (orange); real masses inside (blue dots) or outside (orange crosses)."""
    #errorbars show 90% around the median of the rep mass, the dot is where real mass is -> the real mass should be
    #within 90% of the reproduced mass for about 90% of the planets
    t = table.sort_values("r_obs")
    ax.errorbar(t["r_obs"], t["median"], yerr=[t["median"] - t["lower"], t["upper"] - t["median"]],
                fmt="none", color=ORANGE, alpha=0.6, capsize=2, label=f"{LEVEL:.0%} predictive interval")
    inside = t[t["inside"]]
    outside = t[~t["inside"]]
    ax.scatter(inside["r_obs"], inside["m_obs"], color=BLUE, s=18, zorder=3, label="real mass, inside")
    ax.scatter(outside["r_obs"], outside["m_obs"], color=ORANGE, marker="X", s=40, zorder=3, edgecolors="white",
               linewidths=0.5, label="real mass, outside")   # white edge: stands out against the orange bars
    ax.axhline(0, color=INK, lw=0.8, ls=":")
    ax.set_title(f"{title}: {t['inside'].mean():.0%} inside")
    ax.set_xlabel(r"Observed radius [$R_\oplus$]")
    tidy(ax)


def posterior_predictive_check(fits, sample, seed):
    """p-values, figures and per-planet intervals of the three cases (a), (b), (b) no scatter."""
    m_obs = sample["m_obs"].to_numpy(dtype=float)
    idata, idata_ns = fits["scatter"], fits["no_scatter"]

    # (label, short name, replicated data, posterior used for chi2)
    # labels kept short: they are panel titles / row labels on the slides
    cases = [
        ("(a) scatter,\nsame planets", "scatter_same_planets",
         diagnostics.replicate_same_planets(idata, sample, seed=seed), idata),
        ("(b) scatter,\nnew planets", "scatter_new_planets",
         diagnostics.replicate_new_planets(idata, sample, seed=seed), idata),
        ("(b) no scatter,\nnew planets", "no_scatter_new_planets",
         diagnostics.replicate_new_planets(idata_ns, sample, seed=seed), idata_ns),   #without intrinsic scatter
    ]
    m_rep = cases[0][2]
    print("replicated data sets:", m_rep.shape[0], "x", m_rep.shape[1], "planets") #checks that the replicated shapes work

    # test statistics and p-values
    fig_t, axes_t = plt.subplots(len(cases), len(diagnostics.STATISTICS), figsize=(10, 1.9 * len(cases) + 0.4),
                                 constrained_layout=True)
    p_rows = []
    for k, (row, (label, short, m_rep, post)) in enumerate(zip(axes_t, cases)):
        alpha, gamma = diagnostics.draws(post.posterior, "alpha"), diagnostics.draws(post.posterior, "gamma")
        t_rep, t_obs, p = diagnostics.p_values(m_rep, sample, alpha, gamma)
        plot_test_statistics(row, t_rep, t_obs, p, label, top=(k == 0))
        p_rows.append({"case": short, **p.to_dict()})
        print(f"{label.replace(chr(10), ' ')}: " + ", ".join(f"{k} {v:.2f}" for k, v in p.items()))
    # p near 0.5: the real data are typical for the model; below ~0.05 or above ~0.95: poorly reproduced.
    # As no scatter model chi2 is zero, the masses lie too close to the relation, compared to the observed masses.
    # p = P(T_rep >= T_obs); the legend goes below the figure, the panels are too small for it
    fig_t.legend(*axes_t[0, 0].get_legend_handles_labels(), frameon=False, loc="outside lower center", ncols=2)
    save(fig_t, "ppc_test_statistics.pdf")

    #histograms of the mass distribution of the recovered data and the real data
    fig_d, axes_d = plt.subplots(1, len(cases), figsize=(9, 2.9), sharey=True, constrained_layout=True)
    for ax, (label, _, m_rep, _) in zip(axes_d, cases):
        plot_mass_distribution(ax, m_rep, m_obs, label, np.random.default_rng(seed))
    fig_d.legend(*axes_d[0].get_legend_handles_labels(), frameon=False, loc="outside lower center", ncols=2)
    print("real masses above 40 M_earth (outside the plot):", int((m_obs > 40).sum())) #checks that no mass is outside our range
    save(fig_d, "ppc_mass_distribution.pdf")

    # planet by planet, under (b)
    fig_i, axes_i = plt.subplots(1, 2, figsize=(8, 3.3), sharey=True, constrained_layout=True)
    interval_tables = []
    for ax, (label, short, m_rep, _), title in zip(axes_i, cases[1:], ("model with scatter", "model without scatter")):
        table = diagnostics.predictive_intervals(m_rep, sample, LEVEL)
        plot_intervals(ax, table, title)
        interval_tables.append(table.assign(model=short.removesuffix("_new_planets")))
        print(f"{title}: {table['inside'].mean():.0%} of the real masses inside their {LEVEL:.0%} interval")
    axes_i[0].set_ylabel(r"Observed mass [$M_\oplus$]")
    fig_i.legend(*axes_i[0].get_legend_handles_labels(), frameon=False, loc="outside lower center", ncols=3)
    save(fig_i, "ppc_intervals.pdf")

    pd.DataFrame(p_rows).round(4).to_csv(RESULTS / "ppc_p_values.csv", index=False, lineterminator="\n")
    intervals = pd.concat(interval_tables).rename_axis("planet").reset_index()
    intervals = intervals[["model", "planet", "r_obs", "m_obs", "lower", "median", "upper", "inside"]]
    intervals.round(4).to_csv(RESULTS / "ppc_intervals.csv", index=False, lineterminator="\n")
    print("wrote results/ppc_p_values.csv and results/ppc_intervals.csv")


# ---------------------------------------------------------------- 3. sensitivity

def plot_forest(table, reference_label, reference, params, note=None):
    """90% interval (line) and mean (dot) of every variant: dark grey if robust, orange if |shift| > 0.5;
    grey band: the reference fit. The reference itself gets no row, the band already shows it.
    note: optional line of text below the figure (e.g. the default priors)."""
    ref = table.loc[reference]
    table = table.drop(index=reference)
    fig, axes = plt.subplots(1, len(params), figsize=(8, 0.3 * len(table) + 1.6), sharey=True,
                             constrained_layout=True)
    y = np.arange(len(table))[::-1]
    for ax, p in zip(axes, params):
        band = ax.axvspan(ref[f"{p} 5%"], ref[f"{p} 95%"], color=INK, alpha=0.12, lw=0)
        ax.axvline(ref[f"{p} mean"], color=INK, lw=1, ls="--")
        # the limit: a variant mean outside these lines is shifted (orange)
        for sign in (-1, 1):
            ax.axvline(ref[f"{p} mean"] + sign * diagnostics.SHIFT_MAX * ref[f"{p} sd"], color=ORANGE, lw=1, ls=":")
        shifted = table[f"{p} shift"].abs() > diagnostics.SHIFT_MAX
        colour = np.where(shifted, ORANGE, INK)
        ax.hlines(y, table[f"{p} 5%"], table[f"{p} 95%"], colors=colour, lw=2)
        ax.scatter(table[f"{p} mean"], y, c=colour, zorder=3)
        ax.set_title(LABELS[p])
        ax.spines[["top", "right"]].set_visible(False)  # no grid: the band and the dashed line are enough
    axes[0].set_yticks(y, [label.replace(" R_earth", r" $R_\oplus$") for label in table.index])
    # the legend explains the grey band and the colours (instead of a figure title)
    handles = [band, plt.Line2D([], [], color=ORANGE, lw=1, ls=":"),
               plt.Line2D([], [], color=INK, lw=2, marker="o"), plt.Line2D([], [], color=ORANGE, lw=2, marker="o")]
    labels = [reference_label, f"$\\pm${diagnostics.SHIFT_MAX} sd", f"mean, {LEVEL:.0%} interval",
              f"shifted by more than {diagnostics.SHIFT_MAX} sd"]
    legend = fig.legend(handles, labels, frameon=False, loc="outside lower center", ncols=4,
                        title=note, title_fontsize=9.5)
    if note:
        legend.get_title().set_color(INK)
        legend._legend_box.align = "center"
        # put the note below the legend entries instead of above them
        legend._legend_box._children.reverse()
    return fig


def default_priors_note():
    """The default priors (models.PRIORS) in one line, so the labels of the prior variants can be read."""
    p = models.PRIORS
    return (rf"defaults: $\alpha \sim N({p['alpha_mu']:g}, {p['alpha_sigma']:g})$,  "
            rf"$\gamma \sim N({p['gamma_mu']:g}, {p['gamma_sigma']:g})$,  "
            rf"$\sigma \sim$ HalfNormal$({p['sigma_scale']:g})$,  "
            rf"$\ln R \sim N(\ln 2, {p['ln_r_sigma']:g})$")


def write_table(table, name, params):
    cols = ["planets"] + [f"{p} {k}" for p in params for k in ("mean", "sd", "5%", "95%", "shift", "width")]
    cols += ["M(2 R_E)", "M(2 R_E) 5%", "M(2 R_E) 95%", "divergences", "max r_hat", "min ess", "chi2 p"]
    out = table[cols].astype(float).round(4).astype({"planets": int, "divergences": int})
    out.rename_axis("variant").to_csv(RESULTS / name, lineterminator="\n")
    print(f"wrote results/{name}")


def check_sensitivity(fits, sample, fit_kwargs, seed):
    """Refit the model with scatter for every prior variant and radius range; compare with the reference fit."""
    spec = MODELS["scatter"]
    params, latent = spec["params"], spec["latent"]

    # priors: one changed at a time; the reference is the fit with the default priors
    rows = {"default": diagnostics.posterior_summary(fits["scatter"], sample, params, latent, seed=seed)}
    for label, priors in diagnostics.PRIOR_VARIANTS.items():
        idata = models.fit_model(sample, priors=priors, **fit_kwargs)
        rows[label] = diagnostics.posterior_summary(idata, sample, params, latent, seed=seed)
        print(f"fitted prior variant: {label}", flush=True)
    table = diagnostics.add_shifts(pd.DataFrame(rows).T, "default", params)
    write_table(table, "sensitivity_priors.csv", params)
    save(plot_forest(table, "default priors", "default", params, note=default_priors_note()),
         "sensitivity_priors.pdf")

    # radius ranges: all fits (the full sample too), no divergences
    rows = {}
    for lo, hi in diagnostics.RADIUS_RANGES:
        sub = diagnostics.radius_subset(sample, lo, hi)
        idata = models.fit_model(sub, **fit_kwargs)
        rows[f"{lo:g}-{hi:g} R_earth"] = diagnostics.posterior_summary(idata, sub, params, latent, seed=seed)
        print(f"fitted radius range {lo:g}-{hi:g} R_earth ({len(sub)} planets)", flush=True)
    reference = "1-4 R_earth"
    table = diagnostics.add_shifts(pd.DataFrame(rows).T, reference, params)
    write_table(table, "sensitivity_radius.csv", params)
    save(plot_forest(table, r"all 42 planets (1-4 $R_\oplus$)", reference, params), "sensitivity_radius.pdf")


# ------------------------------------------------ 4. comparison with Wolfgang et al. (2016)

def compare_literature(fits, seed):
    """Our relation (model with scatter) against Wolfgang et al. (2016): table and one-panel figure, 90% level."""
    w16, level = diagnostics.WOLFGANG_2016, LEVEL
    post = fits["scatter"].posterior
    alpha, gamma, sigma = (diagnostics.draws(post, p) for p in ("alpha", "gamma", "sigma"))
    q = [100 * (1 - level) / 2, 50, 100 * (1 + level) / 2]   # 5%, 50% and 95% percentiles

    # table: mean mass and intrinsic scatter (sd) in M_earth at a few radii, ours with the 90% interval
    radii = np.array([1.0, 1.5, 2.0, 3.0, 4.0])
    _, m_mean, m_sd = diagnostics.mass_moments(alpha, gamma, sigma, radii)
    rows = {"radius": radii, "w16_mean_mass": w16["C"] * radii ** w16["gamma"], "w16_scatter": w16["scatter"]}
    for name, x in (("mean_mass", m_mean), ("scatter", m_sd)):
        lo, mid, hi = np.percentile(x, q, axis=0)
        rows.update({f"our_{name}": mid, f"our_{name}_lower": lo, f"our_{name}_upper": hi})
    pd.DataFrame(rows).round(3).to_csv(RESULTS / "wolfgang_comparison.csv", index=False, lineterminator="\n")
    g_lo, g_mid, g_hi = np.percentile(gamma, q)
    print(f"slope gamma: ours {g_mid:.2f} [{g_lo:.2f}, {g_hi:.2f}] ({level:.0%}), Wolfgang et al. {w16['gamma']}; "
          f"P(gamma > {w16['gamma']}) = {(gamma > w16['gamma']).mean():.2f}")
    print("wrote results/wolfgang_comparison.csv")

    # figure: both relations with the 90% range for a single planet, no measured planets (one message per slide)
    r = np.linspace(1, 4, 100)
    _, mean_r, _ = diagnostics.mass_moments(alpha, gamma, sigma, r)
    one_lo, one_hi = diagnostics.single_planet_range(alpha, gamma, sigma, r, level, seed=seed)
    w16_mean = w16["C"] * r ** w16["gamma"]
    k = stats.norm.ppf((1 + level) / 2)          # 1.64: half-width of a 90% normal range in sd

    fig, ax = plt.subplots(figsize=(4.5, 3.3), constrained_layout=True)
    ax.fill_between(r, one_lo, one_hi, color=ORANGE, alpha=0.25, lw=0, label=f"Ours: {level:.0%} range for a single planet")
    ax.plot(r, np.percentile(mean_r, 50, axis=0), color=ORANGE, lw=2, label="Ours: mean mass")
    ax.plot(r, w16_mean - k * w16["scatter"], color=INK, lw=1, ls="--")
    ax.plot(r, w16_mean + k * w16["scatter"], color=INK, lw=1, ls="--",
            label=f"Wolfgang et al.: {level:.0%} range")
    ax.plot(r, w16_mean, color=INK, lw=2, label="Wolfgang et al.: mean mass")
    ax.axhline(0, color=INK, lw=0.8, ls=":")
    ax.set_xlabel(r"Radius [$R_\oplus$]")
    ax.set_ylabel(r"Mass [$M_\oplus$]")
    ax.set_ylim(top=50)     # room above the curves for the legend
    # legend order: each mean (solid line) before its range (band / dashed lines)
    handles, labels = ax.get_legend_handles_labels()
    order = [1, 0, 3, 2]
    ax.legend([handles[i] for i in order], [labels[i] for i in order], frameon=False, loc="upper left")
    tidy(ax)
    save(fig, "wolfgang_comparison.pdf")


def main(argv=None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--draws", type=int, default=1000)
    parser.add_argument("--tune", type=int, default=1000)
    parser.add_argument("--chains", type=int, default=4)   # R-hat compares chains: keep several
    parser.add_argument("--seed", type=int, default=2026)
    parser.add_argument("--no-sensitivity", action="store_true", help="skip the 16 refits of the sensitivity analysis")
    args = parser.parse_args(argv)

    sample = data.load_sample()
    fit_kwargs = dict(draws=args.draws, tune=args.tune, chains=args.chains, random_seed=args.seed, progressbar=False)
    # each model is fitted once; all checks use the same fits
    fits = {name: spec["fit"](sample, **fit_kwargs) for name, spec in MODELS.items()}

    check_convergence(fits, args.seed)
    posterior_predictive_check(fits, sample, args.seed)
    compare_literature(fits, args.seed)
    if not args.no_sensitivity:
        check_sensitivity(fits, sample, fit_kwargs, args.seed)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
