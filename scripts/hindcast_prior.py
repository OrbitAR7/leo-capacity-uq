#!/usr/bin/env python3
"""Prior-predictive hindcast of the LEO population, 1957-2025, against the catalogue.

Samples the input ranges in ``leo_capacity_uq.hindcast.HINDCAST_INPUTS``
(from the literature and the catalogue, not fitted), runs the model from
1957 with the catalogue's launches, large breakups and mission-related
objects as forcing, and compares
year-end LEO stocks of intact objects and debris with the catalogue.

Writes results/hindcast_prior.csv and results/hindcast_prior.md; the
ensemble goes to results/cache/hindcast_prior.npz (git-ignored).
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
from scipy.stats import qmc

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _provenance import REPO, Clock, git_commit, header  # noqa: E402

from leo_capacity_uq import catalogue as c  # noqa: E402
from leo_capacity_uq import data, hindcast, priors  # noqa: E402
from leo_capacity_uq.collisions import D, N, S  # noqa: E402
from leo_capacity_uq.model import SimulationError  # noqa: E402
from leo_capacity_uq.shells import ShellGrid  # noqa: E402

SEED = 20261209
FIRST, LAST = 1957, 2025
MIN_EVENT = 50
_CTX = None


def _init(ctx):
    global _CTX
    _CTX = ctx


def _one(u):
    src, grid, f107, rule = _CTX
    inputs = hindcast.HINDCAST_INPUTS
    v = dict(zip([i.name for i in inputs], priors.to_physical(u, inputs)[0]))
    try:
        x = hindcast.run(src, grid, v, f107, rule=rule)
    except SimulationError:
        return None
    return np.stack([x[:, S].sum(1) + x[:, D].sum(1), x[:, N].sum(1)], axis=1)


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--samples", type=int, default=256, help="power of two")
    ap.add_argument("--rule", default="breakup_model", choices=["breakup_model", "mocat3"])
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    args = ap.parse_args(argv)
    clock = Clock()

    s = c.load_celestrak(data.verify("celestrak_satcat.csv"))
    g = c.load_gcat(data.verify("gcat_satcat.tsv"))
    grid = ShellGrid.uniform(200.0, 2000.0, 36)
    src = hindcast.historical_sources(s, g, grid, FIRST, LAST, min_event=MIN_EVENT)
    f107 = hindcast.yearly_f107(data.verify("SW-All.csv"))
    obs_intact, obs_debris = hindcast.observed_stocks(g, grid, src.years)

    inputs = hindcast.HINDCAST_INPUTS
    u = qmc.Sobol(len(inputs), scramble=True, seed=SEED).random(args.samples)
    with Pool(args.workers, initializer=_init, initargs=((src, grid, f107, args.rule),)) as pool:
        res = pool.map(_one, list(u), chunksize=4)
    failed = sum(r is None for r in res)
    ens = np.array([r for r in res if r is not None])  # (M, Y, 2)
    cache = REPO / "results" / "cache"
    cache.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(cache / "hindcast_prior.npz", ensemble=ens, years=src.years, observed_intact=obs_intact,
                        observed_debris=obs_debris, points=u, commit=git_commit())

    q = np.percentile(ens, [5, 50, 95], axis=0)  # (3, Y, 2)
    with open(REPO / "results" / "hindcast_prior.csv", "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["year", "observed_intact", "model_intact_p05", "model_intact_p50", "model_intact_p95",
                    "observed_debris", "model_debris_p05", "model_debris_p50", "model_debris_p95",
                    "launched_payloads", "launched_rocket_stages", "injected_debris", "small_breakup_fragments"])
        for k, y in enumerate(src.years):
            w.writerow([y, obs_intact[k], *(f"{q[j, k, 0]:.1f}" for j in range(3)), obs_debris[k],
                        *(f"{q[j, k, 1]:.1f}" for j in range(3)), int(src.launch_S[k].sum()),
                        int(src.launch_D[k].sum()), int(src.injected_N[k].sum()),
                        int(src.small_breakup_fragments[k])])

    def coverage(col, obs, lo_year, hi_year):
        sel = (src.years >= lo_year) & (src.years <= hi_year)
        inside = (q[0, sel, col] <= obs[sel]) & (obs[sel] <= q[2, sel, col])
        return inside.mean(), sel.sum()

    lines = [
        "# Prior-predictive hindcast, 1957-2025",
        "",
        header("hindcast_prior.py", clock, seed=SEED),
        "The model is run from 1957 with input values drawn from ranges set from the literature and the "
        "catalogue, before any fitting. "
        "The band is what those ranges allow; it is not a calibrated prediction.",
        "",
        "## Setup",
        "",
        f"- {args.samples} draws (scrambled Sobol' points) of the {len(inputs)} inputs below; failed runs: {failed}. "
        f"Collision outcome rule: {args.rule}.",
        f"- Forcing from the catalogue, {FIRST}-{LAST}: {src.launch_S.sum():,.0f} payloads and {src.launch_D.sum():,.0f} "
        f"rocket stages launched into LEO shells; {src.injected_N.sum():,.0f} debris and mission-related objects "
        f"injected at their separation dates (all except fragments of breakups with fewer than {MIN_EVENT} catalogued "
        f"pieces, {src.small_breakup_fragments.sum():,.0f} objects, which the explosion rate stands for). Left out "
        f"because their mean altitude is outside 200-2000 km: {src.dropped}.",
        "- Observed: GCAT year-end LEO stocks with mean altitude in 200-2000 km; intact = payloads and rocket "
        "stages, debris = debris and components.",
        "- Solar activity: yearly mean observed F10.7.",
        "",
        "| Input | Range | Scale | Basis |",
        "|---|---|---|---|",
    ]
    for inp in inputs:
        lines.append(f"| {inp.label} | {inp.low:g} to {inp.high:g} {inp.unit} | {inp.scale} | {inp.source} |")
    lines += ["", "## Coverage of the observed stocks by the 90% band", "",
              "| Period | Intact objects | Debris |", "|---|---|---|"]
    for lo, hi in ((1957, 1980), (1981, 2000), (2001, 2010), (2011, 2025), (1957, 2025)):
        ci, n = coverage(0, obs_intact, lo, hi)
        cd, _ = coverage(1, obs_debris, lo, hi)
        lines.append(f"| {lo}-{hi} ({n} years) | {ci:.0%} | {cd:.0%} |")
    lines += ["", "## Selected years", "",
              "| Year | Intact, observed | Intact, model median [90% band] | Debris, observed | Debris, model median [90% band] |",
              "|---|---|---|---|---|"]
    for y in (1965, 1975, 1985, 1995, 2000, 2006, 2008, 2010, 2015, 2020, 2025):
        k = int(np.flatnonzero(src.years == y)[0])
        lines.append(f"| {y} | {obs_intact[k]:,} | {q[1, k, 0]:,.0f} [{q[0, k, 0]:,.0f}, {q[2, k, 0]:,.0f}] | "
                     f"{obs_debris[k]:,} | {q[1, k, 1]:,.0f} [{q[0, k, 1]:,.0f}, {q[2, k, 1]:,.0f}] |")
    (REPO / "results" / "hindcast_prior.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
