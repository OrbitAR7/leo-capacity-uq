#!/usr/bin/env python3
"""Rank the projection's inputs again with the drag and fragment inputs fitted to the catalogue.

The calibration (``calibrate_hindcast.py``) fits fragments per breakup, both
ballistic coefficients and the density. Their posterior draws are
correlated, so they enter the Saltelli design as one group, sampled jointly
from the posterior (group Sobol' indices; valid because the group is
independent of the other inputs). The other inputs keep their ranges from
``priors.py``.

Two links carry the fit over to the projection:

- Density. The hindcast's density factor is s (F10.7 / mean F10.7)^k with
  observed yearly F10.7; the projection's is s' (1 + A cos(...)), whose
  long-run mean is s'. The two long-run means are matched:
  s' = s * mean over 1957-2025 of (F10.7 / mean)^k.
- Explosions. The catalogue gives the fragments explosions add each year,
  which fixes the product of the explosion rate and the fragments per
  explosion. The projection's explosion range (``priors.py``) was derived
  with the breakup model's count, so here the rate is that range divided by
  the fragments-per-breakup multiplier, which keeps the catalogued fragment
  production whatever the multiplier.

To separate what the fit changes from what this grouping changes, the same
design is also run with the group drawn from its prior ranges (case
``prior``). Writes results/sobol_posterior.md and .csv; runs go to
results/cache/sobol_posterior.npz.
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
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _provenance import REPO, Clock, git_commit, header  # noqa: E402
from sobol_projection import build_setup  # noqa: E402

from leo_capacity_uq import calibration as cal  # noqa: E402
from leo_capacity_uq import data, hindcast, priors, projection  # noqa: E402
from leo_capacity_uq import sensitivity as sa  # noqa: E402
from leo_capacity_uq.model import SimulationError  # noqa: E402

SEED_SALTELLI = 20261214
SEED_DRAWS = 20261215
SEED_BOOT = 20261208
GROUP = ("fragment_scale", "ballistic_N", "ballistic_D", "density_scale")
GROUP_LABEL = "Fragments per breakup, ballistic coefficients and density (one group)"
CALIBRATION = REPO / "results" / "cache" / "calibration.npz"
HINDCAST_YEARS = range(1957, 2026)
LABELS = {
    "explosion_rate": "Explosion rate (catalogued fragment production)",
    "lifetime": "Operational lifetime",
    "disposal_constellation": "Disposal, constellation satellites",
    "disposal_other": "Disposal, other satellites",
    "alpha_active": "Collision-avoidance failure, with debris",
    "alpha_active_pair": "Collision-avoidance failure, between active satellites",
    "solar_amplitude": "Solar-cycle amplitude",
}
_CTX = None


def independent_inputs() -> tuple[priors.Input, ...]:
    return tuple(i for i in priors.PROJECTION_INPUTS if i.name not in GROUP)


def group_table(case: str, m: int, rng: np.random.Generator) -> np.ndarray:
    """m rows of (fragment_scale, ballistic_N, ballistic_D, projection density scale)."""
    f107 = hindcast.yearly_f107(data.verify("SW-All.csv"))
    f = np.array([f107[y] for y in HINDCAST_YEARS])
    ratio = f / f.mean()
    if case == "posterior":
        z = np.load(CALIBRATION)
        chains = z["chains"]
        kept = chains[:, chains.shape[1] // 2:].reshape(-1, chains.shape[2])
        v = cal.to_values(kept[rng.choice(kept.shape[0], size=m, replace=False)])
    else:
        u = rng.uniform(size=(m, len(cal.CALIBRATED_INPUTS)))
        v = {inp.name: inp.from_unit(u[:, j]) for j, inp in enumerate(cal.CALIBRATED_INPUTS)}
    mean_factor = np.mean(ratio[None, :] ** v["f107_exponent"][:, None], axis=1)
    return np.column_stack([v["fragment_scale"], v["ballistic_N"], v["ballistic_D"],
                            v["density_scale"] * mean_factor])


def _init(ctx):
    global _CTX
    _CTX = ctx


def _one(u):
    setup, inputs, table = _CTX
    v = dict(zip([i.name for i in inputs], priors.to_physical(u[:-1], inputs)[0]))
    row = table[min(int(u[-1] * len(table)), len(table) - 1)]
    v.update(zip(GROUP, row))
    v["explosion_rate"] = v["explosion_rate"] / v["fragment_scale"]
    try:
        out, runaway = projection.run(setup, v)
        return out, runaway, False
    except SimulationError:
        return np.full(len(projection.output_names()), np.nan), False, True


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--n", type=int, default=2048, help="Saltelli base sample size (power of two)")
    ap.add_argument("--draws", type=int, default=4096, help="rows of the group table")
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument("--boot", type=int, default=1000)
    ap.add_argument("--from-cache", action="store_true")
    args = ap.parse_args(argv)
    clock = Clock()

    setup, _ = build_setup("breakup_model")
    inputs = independent_inputs()
    d = len(inputs) + 1  # last column picks a row of the group table
    design = sa.saltelli_design(d, args.n, seed=SEED_SALTELLI)
    pts = design.points()
    names = projection.output_names()
    cache = REPO / "results" / "cache" / "sobol_posterior.npz"
    tables, outputs = {}, {}
    if args.from_cache:
        z = np.load(cache)
        if not np.array_equal(z["points"], pts):
            raise SystemExit(f"{cache} does not match the current design; rerun without --from-cache")
        for case in ("prior", "posterior"):
            tables[case], outputs[case] = z[f"table_{case}"], z[f"outputs_{case}"]
        runs_commit = str(z["commit"])
    else:
        for case in ("prior", "posterior"):
            tables[case] = group_table(case, args.draws, np.random.default_rng(SEED_DRAWS))
            with Pool(args.workers, initializer=_init, initargs=((setup, inputs, tables[case]),)) as pool:
                res = pool.map(_one, list(pts), chunksize=32)
            outputs[case] = np.array([r[0] for r in res])
        runs_commit = git_commit()
        np.savez_compressed(cache, points=pts, commit=runs_commit,
                            **{f"table_{k}": v for k, v in tables.items()},
                            **{f"outputs_{k}": v for k, v in outputs.items()})

    labels = [LABELS[i.name] for i in inputs] + [GROUP_LABEL]
    results = {}
    failed = {}
    for case, f in outputs.items():
        fa, fb, fab = design.split(f)
        keep = ~(np.isnan(fa).any(1) | np.isnan(fb).any(1) | np.isnan(fab).any(axis=(0, 2)))
        failed[case] = int((~keep).sum())
        for k, name in enumerate(names):
            results[case, name] = sa.sobol_indices(fa[keep, k], fb[keep, k], fab[:, keep, k], n_boot=args.boot,
                                                   seed=SEED_BOOT)
    with open(REPO / "results" / "sobol_posterior.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["case", "output", "input", "S1", "S1_low", "S1_high", "ST", "ST_low", "ST_high"])
        for (case, name), r in results.items():
            for g, lab in enumerate([i.name for i in inputs] + ["group"]):
                w.writerow([case, name, lab, *(f"{x:.5f}" for x in (r.first[g], *r.first_ci[g], r.total[g],
                                                                     *r.total_ci[g]))])

    def cell(r, g):
        return f"{r.total[g]:.2f} [{r.total_ci[g][0]:.2f}, {r.total_ci[g][1]:.2f}]"

    tab = {case: tables[case] for case in tables}
    lines = [
        "# Sensitivity of the projection with the fitted drag and fragment inputs",
        "",
        header("sobol_posterior.py", clock, seed=SEED_SALTELLI),
        f"Runs from commit {runs_commit}. Breakup-model collision rule; same starting population and launch "
        "scenario as `sobol_breakup_model.md`.",
        "",
        "## Setup",
        "",
        f"- Saltelli design, N = {args.n}, {len(inputs)} independent inputs plus one group: "
        f"{len(pts):,} runs per case; failed runs: prior {failed['prior']}, posterior {failed['posterior']}.",
        f"- Group: {', '.join(GROUP)}, sampled jointly from a table of {args.draws} rows: posterior draws from "
        "`calibration.md` (case posterior), or independent draws over the calibration's prior ranges (case prior).",
        "- Projection density = fitted density scale times the 1957-2025 mean of (F10.7 / mean)^k. "
        "Explosion rate = the range in `priors.py` divided by the fragments-per-breakup multiplier.",
        "",
        "| Group input | Prior median [90%] | Posterior median [90%] |",
        "|---|---|---|",
    ]
    for j, name in enumerate(GROUP):
        lab = "density scale for the projection (long-run mean)" if name == "density_scale" else name
        a, b = (np.percentile(tab[c][:, j], [5, 50, 95]) for c in ("prior", "posterior"))
        lines.append(f"| {lab} | {a[1]:.3g} [{a[0]:.3g}, {a[2]:.3g}] | {b[1]:.3g} [{b[0]:.3g}, {b[2]:.3g}] |")
    for lab, (i, j) in (("B_N x density", (1, 3)), ("B_D x density", (2, 3))):
        a, b = (np.percentile(tab[c][:, i] * tab[c][:, j], [5, 50, 95]) for c in ("prior", "posterior"))
        lines.append(f"| {lab} [m^2/kg] | {a[1]:.3g} [{a[0]:.3g}, {a[2]:.3g}] | {b[1]:.3g} [{b[0]:.3g}, {b[2]:.3g}] |")

    for h in (100, 200):
        lines += ["", f"## Total indices of log10(1 + N) at {h} years, 95% intervals", "",
                  "| Input | " + " | ".join(f"{b} prior | {b} posterior" for b in ("all fragments",)) + " | " +
                  " | ".join(f"{int(lo)}-{int(hi)} km, posterior" for lo, hi in projection.BANDS_KM) + " |",
                  "|---|---|---|" + "---|" * len(projection.BANDS_KM)]
        for g, lab in enumerate(labels):
            row = [lab, cell(results["prior", f"log10N_total_{h}yr"], g),
                   cell(results["posterior", f"log10N_total_{h}yr"], g)]
            row += [cell(results["posterior", f"log10N_{int(lo)}-{int(hi)}km_{h}yr"], g)
                    for lo, hi in projection.BANDS_KM]
            lines.append("| " + " | ".join(row) + " |")
        r_pr, r_po = results["prior", f"log10N_total_{h}yr"], results["posterior", f"log10N_total_{h}yr"]
        lines.append(f"| Sum of first-order indices | {r_pr.first.sum():.2f} | {r_po.first.sum():.2f} |" +
                     " |" * len(projection.BANDS_KM))

    lines += ["", "## Spread of the projection (pooled A and B rows)", "",
              "| Output | Prior: 5% | median | 95% | Posterior: 5% | median | 95% |", "|---|---|---|---|---|---|---|"]
    for name in ("log10N_total_50yr", "log10N_total_100yr", "log10N_total_200yr", "doubling_time_yr"):
        k = names.index(name)
        cells = []
        for case in ("prior", "posterior"):
            fa, fb, _ = design.split(outputs[case])
            x = np.concatenate([fa[:, k], fb[:, k]])
            x = x[np.isfinite(x)]
            q = np.percentile(10.0 ** x - 1.0 if name.startswith("log10N") else x, [5, 50, 95])
            cells += [f"{v:,.0f}" for v in q]
        lines.append(f"| {name.replace('log10N', 'N')} | " + " | ".join(cells) + " |")
    (REPO / "results" / "sobol_posterior.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
