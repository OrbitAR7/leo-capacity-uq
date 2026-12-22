#!/usr/bin/env python3
"""Figures for the README and docs/study.md, from the generated result tables.

Reads results/hindcast_prior.csv, results/sobol_<rule>[_counts].csv for
both collision rules, and the calibration's results/hindcast_posterior.csv and
results/calibration_posterior.csv; writes PDF and PNG files to
results/figures/.

Colours: categorical slots of a palette checked for colour-vision deficiency
(adjacent pairs, light surface); every series also has its own marker or line
style and a direct label, so the figures read in greyscale.
"""

from __future__ import annotations

import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _provenance import REPO  # noqa: E402

INK, INK2, GRID = "#191919", "#666666", "#e6e6e6"
SERIES = ["#257de0", "#f47230", "#00b894", "#f2a600", "#ee7fac"]
MARKERS = ["o", "s", "^", "D", "v"]
OUT = REPO / "results" / "figures"

LABELS = {
    "fragment_scale": "Fragments per breakup",
    "ballistic_N": "Fragment ballistic coefficient",
    "ballistic_D": "Derelict ballistic coefficient",
    "density_scale": "Mean atmospheric density",
    "solar_amplitude": "Solar-cycle amplitude",
    "explosion_rate": "Explosion rate",
    "lifetime": "Operational lifetime",
    "disposal_constellation": "Disposal, constellation satellites",
    "disposal_other": "Disposal, other satellites",
    "alpha_active": "Avoidance failure, debris",
    "alpha_active_pair": "Avoidance failure, satellites",
    "delta": "Disabling ratio (MOCAT-3 rule)",
    "f107_exponent": "Density response to F10.7",
    "disposal_historical": "Disposal fraction to 2000",
    "disposal_recent": "Disposal fraction from 2015",
}
BANDS = ["200-500", "500-700", "700-900", "900-1200", "1200-2000"]
RULES = (("breakup_model", "Breakup-model rule"), ("mocat3", "MOCAT-3 rule"))


def style(ax):
    ax.spines[["top", "right"]].set_visible(False)
    ax.spines[["left", "bottom"]].set_color(INK2)
    ax.tick_params(colors=INK2, labelsize=8)
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def save(fig, name):
    OUT.mkdir(parents=True, exist_ok=True)
    for ext in ("pdf", "png"):
        fig.savefig(OUT / f"{name}.{ext}", dpi=200, bbox_inches="tight", facecolor="white")
    plt.close(fig)


def read(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh))


def hindcast_figure():
    rows = read(REPO / "results" / "hindcast_prior.csv")
    y = np.array([int(r["year"]) for r in rows])
    fig, axes = plt.subplots(2, 1, figsize=(7.0, 6.2), sharex=True)
    for ax, key, title in ((axes[0], "intact", "Intact objects in LEO (payloads and rocket stages)"),
                           (axes[1], "debris", "Catalogued debris in LEO (fragments and mission-related objects)")):
        obs = np.array([float(r[f"observed_{key}"]) for r in rows])
        lo, med, hi = (np.array([float(r[f"model_{key}_{q}"]) for r in rows]) for q in ("p05", "p50", "p95"))
        ax.fill_between(y, lo, hi, color=SERIES[0], alpha=0.18, linewidth=0, label="Model, 90% prior band")
        ax.plot(y, med, color=SERIES[0], linewidth=2, linestyle="--", label="Model, prior median")
        ax.plot(y, obs, color=INK, linewidth=2, label="Catalogue (GCAT)")
        ax.set_title(title, fontsize=9.5, color=INK, loc="left")
        ax.set_ylabel("Objects", fontsize=8.5, color=INK2)
        style(ax)
        # Keep the two end labels apart when the lines end close together.
        gap = 0.07 * max(hi.max(), obs.max())
        y_obs, y_med = obs[-1], med[-1]
        if abs(y_obs - y_med) < gap:
            mid = 0.5 * (y_obs + y_med)
            y_obs, y_med = (mid + gap / 2, mid - gap / 2) if y_obs >= y_med else (mid - gap / 2, mid + gap / 2)
        ax.text(y[-1] + 0.8, y_obs, "catalogue", fontsize=7.5, color=INK, va="center")
        ax.text(y[-1] + 0.8, y_med, "model median", fontsize=7.5, color=INK2, va="center")
        ax.set_xlim(1957, 2033)
    for yr, lab in ((2007, "2007 ASAT test"), (2009, "2009 collision"), (2021, "2021 ASAT test")):
        axes[1].axvline(yr, color=INK2, linewidth=0.7, linestyle=":")
        axes[1].text(yr - 0.4, axes[1].get_ylim()[1] * 0.97, lab, rotation=90, fontsize=6.5, color=INK2,
                     ha="right", va="top")
    axes[0].legend(frameon=False, fontsize=7.5, loc="upper left")
    axes[1].set_xlabel("Year (end of year)", fontsize=8.5, color=INK2)
    save(fig, "hindcast_prior")


def sobol_rows(rule):
    return read(REPO / "results" / f"sobol_{rule}.csv")


def total_index_figure():
    data = {rule: sobol_rows(rule) for rule, _ in RULES}
    inputs = list(dict.fromkeys(r["input"] for r in data["mocat3"]))
    mean_st = {i: np.mean([float(r["ST"]) for r in data["breakup_model"] if r["input"] == i
                           and r["output"].endswith("_100yr") and "total" not in r["output"]] or [0.0])
               for i in inputs}
    order = sorted(inputs, key=lambda i: mean_st[i])
    fig, axes = plt.subplots(1, len(BANDS), figsize=(11.0, 4.6), sharey=True)
    for b, (ax, band) in enumerate(zip(axes, BANDS)):
        out = f"log10N_{band}km_100yr"
        for k, (rule, label) in enumerate(RULES):
            pts = {r["input"]: r for r in data[rule] if r["output"] == out}
            labelled = b > 0
            for j, inp in enumerate(order):
                if inp not in pts:
                    continue
                r = pts[inp]
                yy = j + (0.17 if k == 0 else -0.17)
                st, lo, hi = float(r["ST"]), float(r["ST_low"]), float(r["ST_high"])
                ax.plot([max(lo, 0), hi], [yy, yy], color=SERIES[k], linewidth=1.4)
                ax.plot(st, yy, marker=MARKERS[k], color=SERIES[k], markersize=5, linestyle="none",
                        markeredgecolor="white", markeredgewidth=0.6, label=None if labelled else label)
                labelled = True
        ax.set_title(f"{band} km", fontsize=9, color=INK)
        ax.set_xlim(-0.02, 1.0)
        ax.set_xticks([0, 0.5, 1])
        style(ax)
        ax.set_xlabel("Total index", fontsize=8, color=INK2)
    axes[0].set_yticks(range(len(order)), [LABELS[i] for i in order], fontsize=8)
    fig.legend(loc="upper center", ncol=2, frameon=False, fontsize=8.5, bbox_to_anchor=(0.55, 1.03))
    fig.suptitle("Sobol' total index of log10(1 + fragment count) at 100 years, by altitude band (95% bootstrap interval)",
                 fontsize=9.5, color=INK, y=1.08)
    save(fig, "sobol_total_by_band")


def interaction_figure():
    fig, axes = plt.subplots(2, 2, figsize=(9.0, 6.6), sharex=True, sharey=True)
    horizons = [50, 100, 200]
    scales = (("", "log10N", "log10(1 + N)"), ("_counts", "N", "the count N"))
    for row, (suffix, prefix, scale_label) in enumerate(scales):
        for col, (rule, label) in enumerate(RULES):
            ax = axes[row, col]
            rows = read(REPO / "results" / f"sobol_{rule}{suffix}.csv")
            for k, band in enumerate(BANDS + ["total"]):
                sums = []
                for h in horizons:
                    out = f"{prefix}_{band}km_{h}yr" if band != "total" else f"{prefix}_total_{h}yr"
                    sums.append(sum(float(r["S1"]) for r in rows if r["output"] == out))
                if band == "total":
                    ax.plot(horizons, sums, color=INK, linewidth=2.2, marker="o", markersize=6, label="all altitudes")
                else:
                    ax.plot(horizons, sums, color=SERIES[k], linewidth=2, marker=MARKERS[k], markersize=6,
                            markeredgecolor="white", markeredgewidth=0.6, label=f"{band} km")
            ax.axhline(1.0, color=INK2, linewidth=0.8, linestyle=":")
            ax.text(205, 1.01, "no interactions", fontsize=7, color=INK2, va="bottom", ha="right")
            ax.set_title(f"{label}, indices of {scale_label}", fontsize=9.5, color=INK, loc="left")
            ax.set_xticks(horizons)
            ax.set_xlim(40, 210)
            ax.set_ylim(0.0, 1.1)
            style(ax)
            if row == 1:
                ax.set_xlabel("Projection horizon [years]", fontsize=8.5, color=INK2)
        axes[row, 0].set_ylabel("Sum of first-order indices", fontsize=8.5, color=INK2)
    axes[0, 0].legend(frameon=False, fontsize=7.5, loc="lower left")
    fig.tight_layout()
    save(fig, "first_order_sum")


def calibration_figure():
    rows = read(REPO / "results" / "hindcast_posterior.csv")
    y = np.array([int(r["year"]) for r in rows])
    fig = plt.figure(figsize=(11.0, 5.6))
    gs = fig.add_gridspec(2, 2, width_ratios=[1.55, 1.0], hspace=0.35, wspace=0.85)
    for i, (key, title) in enumerate((("intact", "Intact objects in LEO"), ("debris", "Debris in LEO"))):
        ax = fig.add_subplot(gs[i, 0])
        obs = np.array([float(r[f"observed_{key}"]) for r in rows])
        for case, colour, label in (("prior", SERIES[1], "before fitting"), ("posterior", SERIES[0], "fitted")):
            lo, med, hi = (np.array([float(r[f"{case}_{key}_{q}"]) for r in rows]) for q in ("p05", "p50", "p95"))
            ax.fill_between(y, lo, hi, color=colour, alpha=0.18, linewidth=0, label=f"Model, 90% band, {label}")
            ax.plot(y, med, color=colour, linewidth=1.8, linestyle="--" if case == "prior" else "-")
        ax.plot(y, obs, color=INK, linewidth=2, label="Catalogue (GCAT)")
        ax.axvspan(2010.5, y[-1] + 0.5, color=GRID, alpha=0.6, linewidth=0)
        ax.text(2011.5, ax.get_ylim()[1] * 0.95, "held out", fontsize=7.5, color=INK2, va="top")
        ax.set_title(f"{title} (objects in orbit at least a year)", fontsize=9.5, color=INK, loc="left")
        ax.set_xlim(y[0], y[-1] + 0.5)
        style(ax)
        if i == 0:
            ax.legend(frameon=False, fontsize=7, loc="upper left")
        else:
            ax.set_xlabel("Year", fontsize=8.5, color=INK2)
    ax = fig.add_subplot(gs[:, 1])
    post = [r for r in read(REPO / "results" / "calibration_posterior.csv") if not r["input"].startswith("dispersion")]
    post.sort(key=lambda r: float(r["variance_ratio"]))
    ratio = [float(r["variance_ratio"]) for r in post]
    ax.barh(range(len(post)), ratio, color=SERIES[0], height=0.6)
    ax.set_yticks(range(len(post)), [LABELS[r["input"]] for r in post], fontsize=7.5, color=INK)
    ax.invert_yaxis()
    ax.axvline(1.0, color=INK2, linewidth=0.8, linestyle=":")
    ax.set_xlim(0, 1.15)
    ax.set_xlabel("Posterior over prior variance\n(0: fixed by the data, 1: nothing learnt)", fontsize=8, color=INK2)
    ax.set_title("What the 1957-2010 flows pin down", fontsize=9.5, color=INK, loc="left")
    style(ax)
    save(fig, "calibration")


def main() -> int:
    hindcast_figure()
    total_index_figure()
    interaction_figure()
    if (REPO / "results" / "hindcast_posterior.csv").exists():
        calibration_figure()
    print(f"wrote figures to {OUT}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
