#!/usr/bin/env python3
"""How much the collision outcome rule moves the projections: a paired structural comparison.

The same input draws (the inputs common to both rules, delta fixed at the
MOCAT-3 value of 10) are run under the breakup-model rule and the MOCAT-3
rule, and the ratio of outputs is reported. Writes results/rule_comparison.md.
"""

from __future__ import annotations

import os

# The model's matrices are small (108 x 108), so one BLAS thread per process
# is several times faster than a threaded BLAS; the scripts run in parallel
# over processes instead. Must be set before NumPy is imported.
for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import argparse
import sys
from multiprocessing import Pool
from pathlib import Path

import numpy as np
from scipy.stats import qmc

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _provenance import REPO, Clock, header  # noqa: E402
from sobol_projection import build_setup  # noqa: E402

from leo_capacity_uq import priors, projection  # noqa: E402

SEED = 20261210
_CTX = None


def _init(ctx):
    global _CTX
    _CTX = ctx


def _pair(u):
    setups = _CTX
    v = dict(zip([i.name for i in priors.PROJECTION_INPUTS], priors.to_physical(u, priors.PROJECTION_INPUTS)[0]))
    v["delta"] = 10.0
    out = []
    for rule in ("breakup_model", "mocat3"):
        o, runaway = projection.run(setups[rule], v)
        out.append((o, runaway))
    return out


def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    ap.add_argument("--samples", type=int, default=512)
    ap.add_argument("--workers", type=int, default=max(1, (os.cpu_count() or 2) - 1))
    args = ap.parse_args(argv)
    clock = Clock()
    setups = {rule: build_setup(rule)[0] for rule in ("breakup_model", "mocat3")}
    u = qmc.Sobol(len(priors.PROJECTION_INPUTS), scramble=True, seed=SEED).random(args.samples)
    u = np.vstack([np.full(len(priors.PROJECTION_INPUTS), 0.5), u])  # first row: mid-range values
    with Pool(args.workers, initializer=_init, initargs=(setups,)) as pool:
        res = pool.map(_pair, list(u), chunksize=8)
    names = projection.output_names()
    a = np.array([r[0][0] for r in res])
    b = np.array([r[1][0] for r in res])
    ra = np.array([r[0][1] for r in res])
    rb = np.array([r[1][1] for r in res])
    lines = [
        "# Collision outcome rule: paired comparison",
        "",
        header("compare_rules.py", clock, seed=SEED),
        f"{args.samples} draws of the {len(priors.PROJECTION_INPUTS)} inputs shared by both rules (delta = 10), plus the mid-range values, each run "
        "under the breakup-model rule and the MOCAT-3 rule from the same end-2025 state and launch scenario. "
        "Ratios are MOCAT-3 over breakup-model.",
        "",
        f"Runs stopped as runaway (more than 1e8 objects): breakup-model rule {int(ra.sum())}, MOCAT-3 rule {int(rb.sum())}.",
        "",
        "| Output | Mid-range, breakup-model | Mid-range, MOCAT-3 | Ratio over draws: 5% | median | 95% |",
        "|---|---|---|---|---|---|",
    ]
    for k, nm in enumerate(names[:-1]):
        na, nb = 10 ** a[:, k] - 1, 10 ** b[:, k] - 1
        ok = na > 0
        ratio = nb[ok] / na[ok]
        q = np.percentile(ratio, [5, 50, 95])
        lines.append(f"| {nm.replace('log10N', 'N')} | {na[0]:,.0f} | {nb[0]:,.0f} | {q[0]:.2f} | {q[1]:.2f} | {q[2]:.2f} |")
    q = np.percentile(b[:, -1] - a[:, -1], [5, 50, 95])
    lines.append(f"| doubling time [yr], difference | {a[0, -1]:.0f} | {b[0, -1]:.0f} | {q[0]:+.0f} | {q[1]:+.0f} | {q[2]:+.0f} |")
    (REPO / "results" / "rule_comparison.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    return 0


if __name__ == "__main__":
    sys.exit(main())
