"""Render the PLOS ONE figures and generate checked LaTeX result paragraphs."""
import argparse
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.dates as mdates
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
import numpy as np
import pandas as pd
from PIL import Image

ROOT = Path(__file__).resolve().parent
BLUE, ORANGE, GREEN = "#235789", "#a04022", "#126650"
GRAY = "#666666"
WAVES = ("spring", "autumn")
OUTCOMES = ("cases", "occupancy")
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 9, "axes.labelsize": 9,
                     "axes.linewidth": .8, "legend.fontsize": 8, "axes.grid": False,
                     "xtick.direction": "out", "ytick.direction": "out"})


def save(fig, name, folders):
    png, tiff = folders
    fig.savefig(png / (name + ".png"), dpi=300, facecolor="white")
    with Image.open(png / (name + ".png")) as source:
        source.convert("RGB").save(tiff / (name + ".tif"), compression="tiff_lzw", dpi=(300, 300))
    plt.close(fig)


def label(ax, value):
    ax.text(.02, .99, value, transform=ax.transAxes, va="top", ha="left",
            fontweight="bold", bbox=dict(facecolor="white", edgecolor="none", pad=1.8))


def dynamics(folders):
    branches = pd.read_csv(ROOT / "dynamics/equilibria/equilibrium_branches.csv")
    hopf = pd.read_csv(ROOT / "dynamics/hopf/hopf_branches.csv")
    points = json.loads((ROOT / "dynamics/hopf/hopf_points.json").read_text())
    cycles = json.loads((ROOT / "dynamics/hopf/local_periodic_orbits.json").read_text())
    assert len(points) == 5 and len(cycles) == 20
    assert sum(row["nontrivial_floquet_radius"] < 1 for row in cycles) == 14
    assert max(row["closure"] for row in cycles) < 3.1e-9
    fig, axs = plt.subplots(2, 2, figsize=(7.0, 5.2), layout="constrained")
    ax = axs[0, 0]
    for kappa, data in branches.groupby("kappa"):
        color = BLUE if kappa == .0007 else ORANGE
        ax.plot(data.R0, data.I.where(data.stable == 1), color=color,
                label=rf"$\kappa={kappa:g}$")
        ax.plot(data.R0, data.I.where(data.stable == 0), "--", color=color)
    ax.axvline(1, lw=.8, ls=":", color=GRAY)
    ax.set(xlabel=r"$R_0$", ylabel="Infectious at equilibrium", xlim=(.965, 1.08))
    ax.legend(loc="lower right", frameon=False)
    ax = axs[0, 1]
    data = hopf[(hopf.kappa == .0039) & hopf.R0.between(.96, 1.06) & (hopf.I > 24)]
    ax.plot(data.R0, data.maximum_real_eigenvalue, color=BLUE)
    ax.axhline(0, color=GRAY, ls=":", lw=.8)
    ax.scatter([next(p["R0"] for p in points if p["kappa"] == .0039)], [0], color=ORANGE, s=24)
    ax.set(xlabel=r"$R_0$", ylabel="Largest real part (per model day)")
    for ax, kappa, color in ((axs[1, 0], .0018, BLUE), (axs[1, 1], .0039, ORANGE)):
        group = [cycle for cycle in cycles if cycle["kappa"] == kappa]
        for cycle in group[-2:]:
            ax.plot(cycle["S"], cycle["I"], color=color, alpha=.8)
        ax.set(xlabel="Susceptible (people)", ylabel="Infectious (people)")
        ax.ticklabel_format(style="plain", useOffset=False)
    for ax, index in zip(axs.flat, "ABCD"):
        label(ax, index)
    save(fig, "Fig1", folders)


def campaign(folders):
    totals = pd.read_csv(ROOT / "campaign/data/pulse_summary.csv")
    assert tuple(totals[["n_elimination", "n_persistent", "n_unresolved"]].sum()) == (110, 106, 0)
    fig, axs = plt.subplots(1, 3, figsize=(7.1, 2.6), layout="constrained", sharey=True)
    cmap = ListedColormap(["#f2f2f2", "#c3e0ed", "#69a9cb", "#235789"])
    for ax, (beds, data), index in zip(axs, totals.groupby("beds"), "ABC"):
        panel = data.pivot(index="pulse_coverage", columns="pulse_duration", values="n_elimination")
        ax.imshow(panel, aspect="auto", origin="lower", cmap=cmap, vmin=0, vmax=3)
        ax.set_xticks(range(len(panel.columns)), [f"{d:g}" for d in panel.columns])
        ax.set_yticks(range(len(panel.index)), [f"{100*p:g}" for p in panel.index])
        ax.set(xlabel="Duration (model days)")
        ax.text(.03, 1.04, f"{index}   {beds} beds", transform=ax.transAxes, fontweight="bold")
        for row in range(panel.shape[0]):
            for col in range(panel.shape[1]):
                val = panel.iloc[row, col]
                ax.text(col, row, str(val), ha="center", va="center",
                        color="white" if val == 3 else "black")
    axs[0].set_ylabel("Campaign coverage (%)")
    save(fig, "Fig2", folders)


def primary_fit(folders):
    data = pd.read_csv(ROOT / "italy/empirical/validation_05/predictions.csv", parse_dates=["date"])
    fig, axs = plt.subplots(2, 2, figsize=(7.1, 4.8), layout="constrained")
    for wave_no, wave in enumerate(WAVES):
        series = data[data.wave == wave]
        for outcome_no, outcome in enumerate(OUTCOMES):
            ax = axs[outcome_no, wave_no]
            for name, color, title in (("smooth_limited", ORANGE, "Capacity-dependent"),
                                       ("smooth_linear", BLUE, "Linear")):
                ax.fill_between(series.date, series[f"{name}_p10_{outcome}"] / 1000,
                                series[f"{name}_p90_{outcome}"] / 1000, color=color, alpha=.14)
                ax.plot(series.date, series[f"{name}_{outcome}"] / 1000,
                        color=color, lw=1.3, label=title)
            ax.scatter(series.date, series[outcome] / 1000, c="#252525", s=5, label="Observed", zorder=4)
            ax.axvline(series.loc[series.split == "train", "date"].iloc[-1], color=GRAY, ls=":", lw=1)
            ax.xaxis.set_major_locator(mdates.DayLocator(interval=15))
            ax.xaxis.set_major_formatter(mdates.DateFormatter("%d %b"))
            ax.set_ylabel(("New cases" if outcome == "cases" else "Occupied beds") + " (thousands)")
            if outcome_no == 0:
                ax.text(.5, 1.05, wave.capitalize(), transform=ax.transAxes, ha="center", weight="bold")
            label(ax, "ABCD"[outcome_no*2+wave_no])
    axs[0, 0].legend(loc="lower left", frameon=False, markerscale=1.6)
    save(fig, "Fig3", folders)


def rolling(folders, manuscript):
    metrics = pd.read_csv(ROOT / "italy/rolling/metrics.csv")
    keys = ["wave", "origin", "reporting_fraction"]
    linear = metrics[metrics.model == "smooth_linear"]
    limited = metrics[metrics.model == "smooth_limited"]
    paired = limited.merge(linear, on=keys, suffixes=("_limited", "_linear"), validate="many_to_one")
    assert len(paired) == 54
    reference = paired[(paired.beds_limited == 50000) & (paired.reporting_fraction == .25)]
    fig, axs = plt.subplots(1, 2, figsize=(7.1, 3.6), layout="constrained", sharey=True)
    counts, ranges, reference_counts = [], [], []
    for ax, outcome, panel in zip(axs, OUTCOMES, "AB"):
        ratio = paired[f"rmse_{outcome}_limited"] / paired[f"rmse_{outcome}_linear"]
        default_ratio = reference[f"rmse_{outcome}_limited"]/reference[f"rmse_{outcome}_linear"]
        counts.append(int((ratio > 1).sum()))
        reference_counts.append(int((default_ratio > 1).sum()))
        ranges.append((float(ratio.min()), float(ratio.max())))
        for j, ((wave, origin), subset) in enumerate(paired.groupby(["wave", "origin"], sort=False)):
            for k, (rho, group) in enumerate(subset.groupby("reporting_fraction")):
                ratios = group[f"rmse_{outcome}_limited"] / group[f"rmse_{outcome}_linear"]
                y = j + (k-1)*.19
                ax.scatter(ratios, np.full(len(group), y), s=16, color=(BLUE, ORANGE, GREEN)[k],
                           marker=("o", "s", "^")[k], alpha=.82, label=f"{rho:.2f}" if j == 0 else None)
        ax.axvline(1, ls=":", color=GRAY, lw=1)
        ax.set_xscale("log")
        ax.set_xlabel(("Case" if outcome == "cases" else "Occupancy") + " RMSE ratio")
        ax.set_yticks(range(6), [f"{wave.capitalize()} {n} d" for wave in WAVES for n in (28, 35, 42)])
        ax.set_ylim(5.65, -.65)
        ax.text(.02, 1.04, panel, transform=ax.transAxes, fontweight="bold")
    axs[1].legend(title="Reporting fraction", loc="upper right", frameon=True)
    save(fig, "Fig4", folders)
    fits = pd.read_csv(ROOT / "italy/rolling/fitted_parameters.csv")
    assert len(fits) == 72 and fits.max_relative_solver_difference.max() < 1e-5
    prose = (
        f"With the original assumptions of 50,000 beds and a reporting fraction of 0.25, "
        f"linear admissions gave lower case RMSE at {reference_counts[0]} of six cutoffs "
        f"and lower occupancy RMSE at {reference_counts[1]} of six cutoffs. Across the "
        f"54 paired comparisons, linear admissions gave lower RMSE in {counts[0]} case "
        f"comparisons and {counts[1]} occupancy comparisons. The ratios of capacity-dependent "
        f"to linear RMSE ranged from {ranges[0][0]:.2f} to {ranges[0][1]:.2f} for cases and "
        f"from {ranges[1][0]:.2f} to {ranges[1][1]:.2f} for occupancy (Fig~\\ref{{fig:rolling}}). "
        f"The 72 mechanistic forecasts agreed across the two solvers within "
        f"the specified relative tolerance of $10^{{-5}}$."
    )
    (manuscript / "computed_forecast.tex").write_text(prose + "\n", encoding="utf-8")
    print("Rolling RMSE: reference and all:", reference_counts, counts, ranges)


def policy(folders, manuscript):
    estimates = pd.read_csv(ROOT / "italy/empirical/feasible_06/policies.csv")
    sensitivity = pd.read_csv(ROOT / "italy/results/policy_sensitivity.csv")
    assert len(estimates) == 72 and len(sensitivity) == 576
    assert min(estimates.minimum_spare_beds.min(), sensitivity.minimum_spare_beds.min()) >= 0
    subset = estimates[estimates.bed_weight == 1]
    policies = ("prevention_only", "beds_only", "joint")
    names = ("Prevention only", "Beds only", "Joint")
    fig, axs = plt.subplots(2, 2, figsize=(7, 3.6), sharex=True, sharey=True, layout="constrained")
    for ax, panel, (wave, g) in zip(axs.flat, "ABCD", [(w, g) for w in WAVES for g in (.04, .09)]):
        for i, (name, color) in enumerate(zip(policies, (BLUE, ORANGE, GREEN))):
            central = subset[(subset.wave == wave) & (subset.budget == g) & (subset.policy == name)]
            variants = sensitivity[(sensitivity.wave == wave) & (sensitivity.budget == g) &
                                   (sensitivity.policy == name)].reduction
            assert len(central) == 1 and len(variants) == 48
            low, high = np.quantile(variants, [.10, .90])
            ax.hlines(i, low, high, lw=2, color=color)
            ax.scatter(central.reduction, [i], s=22, color=color, zorder=3)
        ax.set_yticks(range(3), names)
        ax.set_ylim(2.55, -.55)
        ax.set_xlim(-3, 83)
        ax.axvline(0, color=GRAY, lw=.8, ls=":")
        ax.text(.03, 1.045, f"{panel}   {wave.capitalize()}, $g={g:.2f}$", transform=ax.transAxes, weight="bold")
    for ax in axs[-1]:
        ax.set_xlabel("Burden reduction (%)")
    save(fig, "Fig5", folders)
    paired = sensitivity.pivot(index=["wave", "budget", "draw"], columns="policy", values="reduction")
    wins = int((paired.prevention_only > paired.beds_only).sum())
    spread = np.abs(paired.joint - paired.prevention_only).max()
    ranges = {name: (paired[name].min(), paired[name].max()) for name in policies}
    prose = (
        f"At equal effort weights, applying the fixed schedules to the 48 residual refits per "
        f"wave gave {wins} of {len(paired)} paired reductions favoring prevention over bed expansion "
        f"across the two effort limits. The prevention-only reduction ranged from "
        f"{ranges['prevention_only'][0]:.1f}\\% to {ranges['prevention_only'][1]:.1f}\\% "
        f"across the refits and limits, and the maximum absolute difference between joint and "
        f"prevention-only reductions was {spread:.2f} percentage points. "
        f"All {len(sensitivity)} controlled refit simulations remained within the assumed "
        f"hospital capacity (Fig~\\ref{{fig:policy}})."
    )
    (manuscript / "computed_policy.tex").write_text(prose + "\n", encoding="utf-8")
    print("Policy sensitivity:", wins, len(paired), spread, ranges)


def main():
    cli = argparse.ArgumentParser()
    cli.add_argument("--previews", type=Path, required=True)
    cli.add_argument("--tiff", type=Path, required=True)
    cli.add_argument("--manuscript", type=Path, required=True)
    args = cli.parse_args()
    folders = (args.previews, args.tiff)
    for folder in (*folders, args.manuscript):
        folder.mkdir(parents=True, exist_ok=True)
    dynamics(folders)
    campaign(folders)
    primary_fit(folders)
    rolling(folders, args.manuscript)
    policy(folders, args.manuscript)


if __name__ == "__main__":
    main()
