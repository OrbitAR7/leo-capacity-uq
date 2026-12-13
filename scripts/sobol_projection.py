#!/usr/bin/env python3
"""Morris screening and Sobol' indices of 200-year projections over the prior ranges.

    python scripts/sobol_projection.py --rule breakup_model
    python scripts/sobol_projection.py --rule mocat3
    python scripts/sobol_projection.py --rule breakup_model --case wide_explosion --n 512

The projection starts from the catalogued LEO population at the end of 2025
and keeps the 2021-2025 mean launch rate per shell constant. The uncertain
inputs and their ranges are in ``leo_capacity_uq.priors``; the indices are
conditional on that launch scenario and on the chosen collision outcome rule.
They use ranges from the literature and the catalogue, not a posterior fitted
to data. Indices are computed on log10(1 + N) and on the fragment count N.

The wide_explosion case replaces the explosion-rate range with the two-decade
sensitivity range ``priors.EXPLOSION_RATE_WIDE``.

Writes results/sobol_<rule>[_<case>].md, .csv (log outputs), _counts.csv
(counts), results/morris_<rule>[_<case>].csv and the raw runs to
results/cache/ (git-ignored).
"""

from __future__ import annotations

import os

# The model's matrices are small (108 x 108), so one BLAS thread per process
# is several times faster than a threaded BLAS; the scripts run in parallel
# over processes instead. Must be set before NumPy is imported.
for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import csv
import itertools
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _provenance import REPO, Clock, git_commit, header  # noqa: E402

from leo_capacity_uq import catalogue as c  # noqa: E402
from leo_capacity_uq import data, priors, projection, scenario  # noqa: E402
from leo_capacity_uq import sensitivity as sa  # noqa: E402
from leo_capacity_uq.model import SimulationError  # noqa: E402
from leo_capacity_uq.shells import ShellGrid  # noqa: E402

SEED_SALTELLI = 20261206
SEED_MORRIS = 20261207
SEED_BOOT = 20261208
START = np.datetime64("2025-12-31")
LAUNCH_YEARS = (2021, 2025)

_SETUP = None
_INPUTS = None


def build_setup(rule: str) -> tuple[projection.Setup, dict]:
    s = c.load_celestrak(data.verify("celestrak_satcat.csv"))
    g = c.load_gcat(data.verify("gcat_satcat.tsv"))
    grid = ShellGrid.uniform(200.0, 2000.0, 36)
    x0 = scenario.initial_population(s, grid, START)
    lam = scenario.recent_launch_rates(s, g, grid, *LAUNCH_YEARS)
    share = scenario.constellation_share(s, grid, *LAUNCH_YEARS)
    info = {"x0": x0.x.sum(axis=1), "x0_outside": x0.outside, "launch": lam.x.sum(axis=1),
            "launch_outside": lam.outside,
            "constellation_launch_share": float(share @ lam.x[0] / lam.x[0].sum())}
    return projection.Setup(grid, x0.x, lam.x[0], lam.x[1], constellation_share=share, rule=rule), info


def inputs_for(rule: str, case: str = "main") -> tuple[priors.Input, ...]:
    inputs = priors.PROJECTION_INPUTS + ((priors.MOCAT3_DELTA,) if rule == "mocat3" else ())
    if case == "wide_explosion":
        inputs = tuple(priors.EXPLOSION_RATE_WIDE if i.name == "explosion_rate" else i for i in inputs)
    return inputs


def count_name(name: str) -> str:
    return name.replace("log10N", "N")


def _init(setup, inputs):
    global _SETUP, _INPUTS
    _SETUP, _INPUTS = setup, inputs


def _one(u):
    v = dict(zip([i.name for i in _INPUTS], priors.to_physical(u, _INPUTS)[0]))
    try:
        out, runaway = projection.run(_SETUP, v)
        return out, runaway, False
    except SimulationError:
        return np.full(len(projection.output_names()), np.nan), False, True


def evaluate(points, setup, inputs, workers):
    with Pool(workers, initializer=_init, initargs=(setup, inputs)) as pool:
        res = pool.map(_one, list(points), chunksize=32)
    out = np.array([r[0] for r in res])
    return out, np.array([r[1] for r in res]), np.array([r[2] for r in res])


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--rule", choices=["breakup_model", "mocat3"], required=True)
    ap.add_argument("--case", choices=["main", "wide_explosion"], default="main",
                    help="wide_explosion: sensitivity case with the explosion rate on 1e-5 to 1e-3")
    ap.add_argument("--n", type=int, default=2048, help="Saltelli base sample size (power of two)")
    ap.add_argument("--morris-r", type=int, default=40, help="Morris trajectories")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--from-cache", action="store_true",
                    help="recompute the indices from results/cache/sobol_<rule>.npz without running the model")
    args = ap.parse_args(argv)
    clock = Clock()

    setup, info = build_setup(args.rule)
    inputs = inputs_for(args.rule, args.case)
    stem = args.rule + ("" if args.case == "main" else f"_{args.case}")
    d = len(inputs)
    names = projection.output_names()
    cache = REPO / "results" / "cache"
    cache_file = cache / f"sobol_{stem}.npz"

    if args.from_cache:
        z = np.load(cache_file)
        args.n = int(z["n"])
        design = sa.saltelli_design(d, args.n, seed=SEED_SALTELLI)
        pts = design.points()
        if (not np.array_equal(pts, z["points"]) or list(z["input_names"]) != [i.name for i in inputs]
                or not np.allclose(z["input_ranges"], [[i.low, i.high] for i in inputs])):
            raise SystemExit(f"{cache_file} does not match the current design; rerun without --from-cache")
        f, runaway, failed = z["outputs"], z["runaway"], z["failed"]
        xm, fm = z["morris_points"], z["morris_outputs"]
        args.morris_r = xm.shape[0] // (d + 1)
        runs_commit = str(z["commit"])
    else:
        # Morris screening.
        xm = sa.morris_design(d, args.morris_r, levels=4, seed=SEED_MORRIS)
        fm, _, _ = evaluate(xm, setup, inputs, args.workers)
        # Saltelli design.
        design = sa.saltelli_design(d, args.n, seed=SEED_SALTELLI)
        pts = design.points()
        f, runaway, failed = evaluate(pts, setup, inputs, args.workers)
        cache.mkdir(parents=True, exist_ok=True)
        runs_commit = git_commit()
        np.savez_compressed(cache_file, points=pts, outputs=f, runaway=runaway, failed=failed,
                            morris_points=xm, morris_outputs=fm, output_names=np.array(names),
                            input_names=np.array([i.name for i in inputs]),
                            input_ranges=np.array([[i.low, i.high] for i in inputs]), n=args.n, commit=runs_commit)

    fa, fb, fab = design.split(f)
    n = args.n
    bad = np.isnan(fa).any(1) | np.isnan(fb).any(1) | np.isnan(fab).any(axis=(0, 2))
    keep = ~bad

    # Count scale: N = 10^(log10(1 + N)) - 1 for the fragment outputs.
    logged = np.array([nm.startswith("log10N") for nm in names])
    counts = tuple(np.where(logged, 10.0 ** x - 1.0, x) for x in (fa, fb, fab))
    ex = [i.name for i in inputs].index("explosion_rate")
    fs = [i.name for i in inputs].index("fragment_scale")
    pair = tuple(sorted((ex, fs)))

    results, results_n, shared = {}, {}, {}
    for scale, (ga, gb, gab), store, label in (("log", (fa, fb, fab), results, lambda s: s),
                                               ("count", counts, results_n, count_name)):
        rows = []
        for k, name in enumerate(names):
            if scale == "count" and not logged[k]:
                continue
            r = sa.sobol_indices(ga[keep, k], gb[keep, k], gab[:, keep, k], n_boot=args.boot, seed=SEED_BOOT)
            store[name] = r
            for i, j in itertools.combinations(range(d), 2):
                shared[scale, name, i, j] = sa.shared_interaction(ga[keep, k], gb[keep, k], gab[:, keep, k], i, j,
                                                                  n_boot=args.boot, seed=SEED_BOOT)
            for g, inp in enumerate(inputs):
                rows.append([label(name), inp.name, r.first[g], *r.first_ci[g], r.total[g], *r.total_ci[g]])
        suffix = "" if scale == "log" else "_counts"
        with open(REPO / "results" / f"sobol_{stem}{suffix}.csv", "w", newline="") as fh:
            w = csv.writer(fh)
            w.writerow(["output", "input", "S1", "S1_low", "S1_high", "ST", "ST_low", "ST_high"])
            w.writerows([[a, b] + [f"{v:.5f}" for v in rest] for a, b, *rest in rows])
    with open(REPO / "results" / f"sobol_{stem}_pairs.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["output", "scale", "input_1", "input_2", "shared", "shared_low", "shared_high"])
        for (scale, name, i, j), (est, ci) in shared.items():
            w.writerow([name if scale == "log" else count_name(name), scale, inputs[i].name, inputs[j].name,
                        f"{est:.5f}", f"{ci[0]:.5f}", f"{ci[1]:.5f}"])

    morris = {}
    good_m = ~np.isnan(fm).any(1)
    with open(REPO / "results" / f"morris_{stem}.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["output", "input", "mu", "mu_star", "sigma"])
        for k, name in enumerate(names):
            if not good_m.all():
                break
            mr = sa.morris_effects(xm, fm[:, k], d)
            morris[name] = mr
            for g, inp in enumerate(inputs):
                w.writerow([name, inp.name, f"{mr.mu[g]:.5f}", f"{mr.mu_star[g]:.5f}", f"{mr.sigma[g]:.5f}"])

    # ----------------------------------------------------------- summary
    rule_text = {"breakup_model": "breakup-model outcome rule (default)",
                 "mocat3": "MOCAT-3 outcome rule (disabling and lethal collisions)"}[args.rule]
    lines = [
        f"# Sobol' indices of the projection, {rule_text}"
        + (", wide explosion-rate range (sensitivity case)" if args.case == "wide_explosion" else ""),
        "",
        header("sobol_projection.py", clock, seed=SEED_SALTELLI)
        + (f"Indices recomputed from cached model runs made at commit {runs_commit}.\n" if args.from_cache else ""),
        "These indices are computed over input ranges from the literature and the catalogue "
        "(`leo_capacity_uq.priors`), not over a posterior fitted to the catalogue. They are conditional on "
        "constant launches at the 2021-2025 mean rate per shell, on the present-day population as the starting "
        "state, and on the collision outcome rule. Fragment outputs are analysed on two scales: log10(1 + N), "
        "which measures relative changes, and the count N itself, which measures absolute ones. A product of "
        "inputs is additive on the log scale and not on the count scale, so the two scales can disagree about "
        "interactions.",
        "",
        "## Setup",
        "",
        f"- Start: catalogued LEO population at the end of 2025: S {info['x0'][0]:,.0f}, D {info['x0'][1]:,.0f}, "
        f"N {info['x0'][2]:,.0f} in 36 shells of 50 km from 200 to 2000 km (outside the grid by mean altitude: "
        f"{info['x0_outside'].sum():,.0f}).",
        f"- Launches: {info['launch'][0]:,.0f} payloads and {info['launch'][1]:,.0f} rocket stages per year "
        f"(mean of {LAUNCH_YEARS[0]}-{LAUNCH_YEARS[1]}), constant for 200 years. Large-constellation satellites "
        f"(names starting {', '.join(scenario.CONSTELLATION_NAMES)}) are "
        f"{info['constellation_launch_share']:.0%} of the payloads in the grid; each shell's disposal fraction "
        "weights the two disposal inputs by its own constellation share.",
        f"- Saltelli design: N = {n} base rows, d = {d} inputs, {pts.shape[0]:,} runs; Morris: {args.morris_r} "
        f"trajectories, 4 levels, {xm.shape[0]:,} runs. 95% intervals from {args.boot} bootstrap resamples.",
        f"- Failed runs: {int(failed.sum())} (rows dropped: {int(bad.sum())}); runs stopped as runaway "
        f"(more than {setup.runaway_cap:.0e} objects): {int(runaway.sum())}.",
        "",
        "## Inputs",
        "",
        "| Input | Range | Scale | Basis |",
        "|---|---|---|---|",
    ]
    for inp in inputs:
        lines.append(f"| {inp.label} | {inp.low:g} to {inp.high:g} {inp.unit} | {inp.scale} | {inp.source} |")

    def tab(title, store, out_names, which="total", rename=lambda s: s):
        lines.extend(["", f"## {title}", "",
                      "| Input | " + " | ".join(rename(o) for o in out_names) + " |", "|---|" + "---|" * len(out_names)])
        for g, inp in enumerate(inputs):
            cells = []
            for on in out_names:
                r = store[on]
                est = r.total[g] if which == "total" else r.first[g]
                ci = r.total_ci[g] if which == "total" else r.first_ci[g]
                cells.append(f"{est:.2f} [{ci[0]:.2f}, {ci[1]:.2f}]")
            lines.append(f"| {inp.name} | " + " | ".join(cells) + " |")
        if which == "first":
            lines.append("| sum | " + " | ".join(f"{store[on].first.sum():.2f}" for on in out_names) + " |")

    band_names = [nm for nm in names if nm.endswith("_100yr") and nm.startswith("log10N")]
    totals = [nm for nm in names if nm.startswith("log10N_total")]
    tab("Total indices of log10(1 + N), fragments by altitude band at 100 years", results, band_names, "total")
    tab("First-order indices of log10(1 + N), fragments by altitude band at 100 years", results, band_names, "first")
    tab("Total indices of log10(1 + N), all fragments, by horizon, and of the doubling time", results,
        totals + ["doubling_time_yr"], "total")
    tab("First-order indices of log10(1 + N), all fragments, by horizon, and of the doubling time", results,
        totals + ["doubling_time_yr"], "first")
    tab("Total indices of the count N, fragments by altitude band at 100 years", results_n, band_names, "total",
        count_name)
    tab("First-order indices of the count N, fragments by altitude band at 100 years", results_n, band_names,
        "first", count_name)
    tab("Total indices of the count N, all fragments, by horizon", results_n, totals, "total", count_name)
    tab("First-order indices of the count N, all fragments, by horizon", results_n, totals, "first", count_name)

    lines += ["", "## Sum of first-order indices (1 means no interactions), with 95% intervals", "",
              "| Output | Scale | 50 yr | 100 yr | 200 yr |", "|---|---|---|---|---|"]
    band_keys = [(f"{int(lo)}-{int(hi)} km", f"log10N_{int(lo)}-{int(hi)}km_{{h}}yr") for lo, hi in projection.BANDS_KM]
    band_keys.append(("all fragments", "log10N_total_{h}yr"))
    for label, pattern in band_keys:
        for scale, store in (("log", results), ("count", results_n)):
            cells = []
            for h in projection.HORIZONS:
                r = store[pattern.format(h=int(h))]
                cells.append(f"{r.first.sum():.2f} [{r.first_sum_ci[0]:.2f}, {r.first_sum_ci[1]:.2f}]")
            lines.append(f"| {label} | {scale} | " + " | ".join(cells) + " |")
    r = results["doubling_time_yr"]
    lines.append(f"| doubling time | not logged | | {r.first.sum():.2f} [{r.first_sum_ci[0]:.2f}, "
                 f"{r.first_sum_ci[1]:.2f}] | |")

    lines += ["", "## Largest shared interactions between two inputs", "",
              "S_Ti + S_Tj - S_T{ij}: the share of variance in terms that involve both inputs, with 95% interval. "
              f"The two largest of the {d * (d - 1) // 2} pairs per output; all pairs are in the _pairs.csv file.", "",
              "| Output | Scale | 50 yr | 100 yr | 200 yr |", "|---|---|---|---|---|"]
    for label, pattern in band_keys:
        for scale in ("log", "count"):
            cells = []
            for h in projection.HORIZONS:
                name = pattern.format(h=int(h))
                top = sorted(((v[0], i, j, v[1]) for (s, nm, i, j), v in shared.items() if s == scale and nm == name),
                             key=lambda r: -r[0])[:2]
                cells.append("; ".join(f"{inputs[i].name} x {inputs[j].name} {e:.2f} [{c[0]:.2f}, {c[1]:.2f}]"
                                       for e, i, j, c in top))
            lines.append(f"| {label} | {scale} | " + " | ".join(cells) + " |")

    lines += ["", "## Shared interaction of explosion rate and fragments per breakup", "",
              "| Output | Scale | 50 yr | 100 yr | 200 yr |", "|---|---|---|---|---|"]
    for label, pattern in band_keys:
        for scale in ("log", "count"):
            cells = []
            for h in projection.HORIZONS:
                est, ci = shared[(scale, pattern.format(h=int(h))) + pair]
                cells.append(f"{est:.2f} [{ci[0]:.2f}, {ci[1]:.2f}]")
            lines.append(f"| {label} | {scale} | " + " | ".join(cells) + " |")

    lines += ["", "## Spread of the outputs (pooled A and B rows)", "",
              "| Output | 5% | median | 95% |", "|---|---|---|---|"]
    pooled = np.vstack([fa[keep], fb[keep]])
    for k, nm in enumerate(names):
        q = np.percentile(pooled[:, k], [5, 50, 95])
        if nm.startswith("log10"):
            lines.append(f"| {nm.replace('log10N', 'N')} | {10**q[0]-1:,.0f} | {10**q[1]-1:,.0f} | {10**q[2]-1:,.0f} |")
        else:
            lines.append(f"| {nm} | {q[0]:.0f} | {q[1]:.0f} | {q[2]:.0f} |")
    if morris:
        mr = morris["log10N_total_100yr"]
        lines += ["", "## Morris screening, all fragments at 100 years", "",
                  "| Input | mu* | mu | sigma |", "|---|---|---|---|"]
        for g in np.argsort(-mr.mu_star):
            lines.append(f"| {inputs[g].name} | {mr.mu_star[g]:.3f} | {mr.mu[g]:.3f} | {mr.sigma[g]:.3f} |")
        lines.append("")
        lines.append("Effects are changes in log10(1 + N) per unit change of the input on [0, 1].")
    (REPO / "results" / f"sobol_{stem}.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
