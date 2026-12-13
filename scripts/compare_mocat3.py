#!/usr/bin/env python3
"""Compare this model with the published MOCAT-3 capacity results.

D'Ambrosio, Lifson and Linares (2022), "The Capacity of Low Earth Orbit
Computed using Source-sink Modeling", arXiv:2206.05345v1, define capacity as
the largest number of active satellites in equilibrium when, in every shell,
the equilibrium count falls short of the collision-free count lambda*Dt by at
most a fraction chi_bar (their Eqs. 19-21). They find the per-shell launch
rates with particle swarm optimisation under an altitude-dependent upper bound
(Eq. 23).

This script reproduces the procedure without an optimiser. Shells are coupled
only by drag from the shell above, so the shells are solved from the top down:
in each shell the launch rate is raised along the equilibrium branch until the
shortfall reaches chi_bar, the branch ends at a fold, or the upper bound is
reached. The stacked per-shell equilibria are then checked as an equilibrium
of the full 20-shell system and its stability is computed.

Runs:
1. MOCAT-3 outcome rule (their Eqs. 16-18), radius = b/2, no drag inflow
   into the top shell, for each chi_bar of their Table 4.
2. The same at chi_bar = 7% with radius = b (the paper's Eq. 7 does not say
   which is meant).
3. The same at chi_bar = 7% with the top-shell inflow of
   ``top_shell_mirror`` (our reading of the paper's boundary condition).
4. This repository's breakup-model rule at chi_bar = 7%.

The first equilibrium of each shell, at the paper's lower bound of 10
launches per year, is found by integrating for 5000 years and polishing with
Newton's method; if the integration fails (runaway) the shell has no
equilibrium and the run is reported as such.

Writes results/mocat3_comparison.md.
"""

from __future__ import annotations

import os

# The model's matrices are small (108 x 108), so one BLAS thread per process
# is several times faster than a threaded BLAS; the scripts run in parallel
# over processes instead. Must be set before NumPy is imported.
for _var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_var, "1")

import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parent))
from _provenance import REPO, Clock, header  # noqa: E402

from leo_capacity_uq import model as m  # noqa: E402
from leo_capacity_uq.collisions import D, N, S  # noqa: E402
from leo_capacity_uq.model import SimulationError  # noqa: E402
from leo_capacity_uq.shells import ShellGrid  # noqa: E402

# D'Ambrosio et al. (2022), Table 2.
GRID = ShellGrid.uniform(200.0, 900.0, 20)
DT_YR = 5.0
# Table 3: mass, diameter b, area A; B = c_D A / m with c_D = 2.2 (Table 2).
MASS = (223.0, 223.0, 0.64)
DIAMETER = (1.49, 1.49, 0.18)
AREA = (1.741, 1.741, 0.02)
BALLISTIC = tuple(2.2 * a / mm for a, mm in zip(AREA, MASS))

# Section 4 and Table 4 of the paper (their numbers, for comparison only).
PAPER_TABLE4 = {  # chi_bar % -> (active satellites, debris)
    1: (3.5e6, 3.4e4), 2: (5.7e6, 9.2e4), 4: (8.9e6, 2.7e5), 7: (12.6e6, 5.0e5),
    20: (18.1e6, 8.5e5), 35: (22.7e6, 2.37e6), 50: (29.1e6, 4.08e6),
}
PAPER_BASELINE = {
    "launch rate [/yr]": 2.7e6,
    "lowest-shell satellites": 3.5e6,
    "lowest-shell collisions [/yr]": 5.0e4,
}


def upper_bound(h_km: np.ndarray) -> np.ndarray:
    """Launch-rate upper bound, Eq. 23 (UB_u = 1e6, UB_l = 70, h_c = 550 km, rho = 70 km),
    with the top five shells set by hand to 330, 150, 130, 100, 70 (Section 4.1)."""
    ub_u, ub_l, h_c, rho = 1e6, 70.0, 550.0, 70.0
    ub = 0.5 * ((ub_u + ub_l) + (ub_u - ub_l) * np.tanh(-(h_km - h_c) / rho))
    ub[-5:] = [330.0, 150.0, 130.0, 100.0, 70.0]
    return ub


class NoEquilibrium(RuntimeError):
    """A shell has no equilibrium even at the lowest launch rate."""


def base_params(radius_factor: float, rule: str, mirror: bool = False) -> m.ModelParameters:
    species = m.Species(
        mass_kg=MASS,
        radius_m=tuple(radius_factor * b for b in DIAMETER),
        ballistic_m2_kg=BALLISTIC,
        drag_free=(True, False, False),
    )
    return m.ModelParameters(
        shells=GRID, species=species, lifetime_yr=DT_YR, disposal_fraction=0.95, v_rel_km_s=10.0,
        alpha_active_pair=0.01, alpha_active=0.2, mocat3_delta=10.0, min_fragment_length_m=0.1,
        collision_rule=rule, top_shell_mirror=mirror,
    )


def shell_model(full: m.ModelParameters, k: int, inflow: np.ndarray, lam: float) -> m.SourceSinkModel:
    """Single-shell model of shell k with a fixed drag inflow from the shell above."""
    e = GRID.edges_km
    src = np.asarray(inflow, float).reshape(3, 1)
    return m.SourceSinkModel(replace(
        full, shells=ShellGrid([e[k], e[k + 1]]), launch_S=[lam],
        external=lambda t: src, top_shell_mirror=(full.top_shell_mirror and k == GRID.n - 1),
    ))


def shortfall(x: np.ndarray, lam: float) -> float:
    return 1.0 - x[S, 0] / (lam * DT_YR)


def solve_shell(full, k, inflow, chi_bar, ub):
    """Largest launch rate in shell k with shortfall <= chi_bar, following the stable branch."""
    lam = 10.0  # the paper's lower bound
    first = shell_model(full, k, inflow, lam)
    try:
        tr = m.simulate(first, np.array([[lam * DT_YR], [0.0], [0.0]]), (0.0, 5000.0), [5000.0])
        x = m.equilibrium(first, tr.x[-1])
    except SimulationError as exc:
        raise NoEquilibrium(f"shell centred at {GRID.centers_km[k]:.1f} km: {exc}") from exc
    limit = "chi_bar"
    if shortfall(x, lam) > chi_bar:
        return lam, x, "lower bound"
    factor = 1.05
    while True:
        lam_next = min(lam * factor, ub)
        try:
            x_next = m.equilibrium(shell_model(full, k, inflow, lam_next), x * lam_next / lam)
        except SimulationError:
            x_next = None
        if x_next is None or np.any(x_next < -1e-6) or shortfall(x_next, lam_next) > chi_bar:
            if x_next is None:
                limit = "fold"
            break
        lam, x = lam_next, x_next
        if lam >= ub:
            return lam, x, "upper bound"
    lo, hi, x_lo = lam, lam_next, x  # bisect between the last feasible and first infeasible rate
    for _ in range(60):
        mid = 0.5 * (lo + hi)
        try:
            x_mid = m.equilibrium(shell_model(full, k, inflow, mid), x_lo * mid / lo)
            ok = np.all(x_mid >= -1e-6) and shortfall(x_mid, mid) <= chi_bar
        except SimulationError:
            ok = False
        if ok:
            lo, x_lo = mid, x_mid
        else:
            hi = mid
        if hi - lo <= 1e-9 * hi:
            break
    return lo, x_lo, limit


def capacity(radius_factor: float, rule: str, chi_bar: float, mirror: bool = False):
    full = base_params(radius_factor, rule, mirror)
    full_model = m.SourceSinkModel(full)
    d = full_model.drag_rates(0.0)
    ub = upper_bound(GRID.centers_km)
    lam = np.zeros(GRID.n)
    x = np.zeros((3, GRID.n))
    limits = []
    for k in range(GRID.n - 1, -1, -1):
        inflow = np.zeros(3) if k == GRID.n - 1 else d[:, k + 1] * x[:, k + 1]
        lam[k], xk, why = solve_shell(full, k, inflow, chi_bar, ub[k])
        x[:, k] = xk[:, 0]
        limits.append(why)
    # The stacked shell equilibria must also be an equilibrium of the coupled
    # system. A shell limited by a fold sits where the Jacobian is singular, so
    # the check is the residual relative to the size of the rate terms rather
    # than a new Newton solve.
    coupled = m.SourceSinkModel(replace(full, launch_S=lam))
    J = coupled.jacobian(0.0, x.ravel())
    rel_resid = np.linalg.norm(coupled.rhs(0.0, x.ravel())) / (
        np.linalg.norm(lam) + np.linalg.norm(np.abs(J) @ np.abs(x.ravel()))
    )
    ev = m.stability_eigenvalues(coupled, x)
    return {
        "lam": lam, "x": x, "rel_resid": rel_resid, "max_real_ev": ev[0].real,
        "complex_pairs": int(np.sum(np.abs(ev.imag) > 1e-12) // 2),
        "collisions": coupled.collision_rates(x), "labels": [r.label for r in coupled.reactions],
        "limits": limits[::-1],
    }


def fmt(v: float) -> str:
    return f"{v:.3g}" if abs(v) < 1e3 else f"{v:.3e}".replace("e+0", "e").replace("e+", "e")


def main() -> int:
    clock = Clock()
    rows = []
    base = {}
    for chi in sorted(PAPER_TABLE4):
        r = capacity(0.5, "mocat3", chi / 100)
        rows.append((chi, r))
        if chi == 7:
            base["mocat3_half"] = r
    notes = []
    for key, args, what in (
        ("mocat3_full", (1.0, "mocat3", 0.07), "With collision radius b instead of b/2"),
        ("breakup", (0.5, "breakup_model", 0.07), "With the breakup-model outcome rule"),
    ):
        try:
            base[key] = capacity(*args)
        except NoEquilibrium as exc:
            base[key] = None
            notes.append(f"{what}, there is no equilibrium even at 10 launches per year in the {exc}")
    try:
        capacity(0.5, "mocat3", 0.07, mirror=True)
        mirror_note = "The top-shell inflow variant converged; see the script output."
    except NoEquilibrium as exc:
        mirror_note = (
            "With the top-shell inflow of `top_shell_mirror` (the top shell receives drag inflow from a "
            "virtual shell above holding the same population), the top shell has no equilibrium even at "
            f"10 launches per year ({exc}). The paper reports 70 launches per year in that shell, so this "
            "reading of its boundary condition is inconsistent with its results, and the runs above use "
            "no inflow from above the grid."
        )

    out = [
        "# Comparison with the published MOCAT-3 capacity results",
        "",
        header("compare_mocat3.py", clock),
        "Reference: D'Ambrosio, Lifson and Linares (2022), arXiv:2206.05345v1. Parameters from their "
        "Tables 2 and 3 (20 shells of 35 km from 200 to 900 km, Dt = 5 yr, P_M = 0.95, alpha = 0.2, "
        "alpha_a = 0.01, delta = 10, v = 10 km/s, Lc = 0.1 m, c_D = 2.2; S and D 223 kg, b = 1.49 m, "
        "A = 1.741 m^2; N 0.64 kg, b = 0.18 m, A = 0.02 m^2), the Vallado exponential atmosphere, "
        "and their launch-rate upper bound (Eq. 23, with the top five shells set as in Section 4.1). "
        "Launch rates are found shell by shell from the top instead of by particle swarm optimisation.",
        "",
        "## Top boundary",
        "",
        mirror_note,
        "",
        "## Capacity against the allowed shortfall (paper Table 4)",
        "",
        "MOCAT-3 outcome rule, collision radius b/2.",
        "",
        "| chi_bar | Satellites, this model | Satellites, paper | Ratio | Debris, this model | Debris, paper | Ratio | Launches /yr | Shells at a fold | Largest real eigenvalue [1/yr] |",
        "|---|---|---|---|---|---|---|---|---|---|",
    ]
    for chi, r in rows:
        s_tot, n_tot = r["x"][S].sum(), r["x"][N].sum()
        ps, pn = PAPER_TABLE4[chi]
        out.append(
            f"| {chi}% | {fmt(s_tot)} | {fmt(ps)} | {s_tot / ps:.2f} | {fmt(n_tot)} | {fmt(pn)} | "
            f"{n_tot / pn:.2f} | {fmt(r['lam'].sum())} | {r['limits'].count('fold')} | {r['max_real_ev']:.3g} |"
        )
    out += [
        "",
        "## Baseline (chi_bar = 7%) under three modelling choices",
        "",
        "| Quantity | Paper | MOCAT-3 rule, radius b/2 | MOCAT-3 rule, radius b | Breakup-model rule, radius b/2 |",
        "|---|---|---|---|---|",
    ]
    keys = ("mocat3_half", "mocat3_full", "breakup")

    def row(name, paper, f):
        cells = ["no equilibrium" if base[k] is None else f(base[k]) for k in keys]
        out.append(f"| {name} | {paper} | " + " | ".join(cells) + " |")

    row("Active satellites", fmt(12.6e6), lambda r: fmt(r["x"][S].sum()))
    row("Derelicts", "not stated", lambda r: fmt(r["x"][D].sum()))
    row("Debris", fmt(5.0e5), lambda r: fmt(r["x"][N].sum()))
    row("Launch rate [/yr]", fmt(PAPER_BASELINE["launch rate [/yr]"]), lambda r: fmt(r["lam"].sum()))
    row("Lowest-shell satellites", fmt(PAPER_BASELINE["lowest-shell satellites"]), lambda r: fmt(r["x"][S, 0]))
    row("Lowest-shell collisions [/yr], excluding disabling events",
        fmt(PAPER_BASELINE["lowest-shell collisions [/yr]"]),
        lambda r: fmt(sum(c[0] for c, lab in zip(r["collisions"], r["labels"]) if "disabling" not in lab)))
    row("Largest real eigenvalue [1/yr]", "negative", lambda r: f"{r['max_real_ev']:.3g}")
    row("Complex eigenvalue pairs", "1", lambda r: str(r["complex_pairs"]))
    row("Shells limited by chi_bar / upper bound / fold", "",
        lambda r: f"{r['limits'].count('chi_bar')} / {r['limits'].count('upper bound')} / {r['limits'].count('fold')}")
    row("Residual of the stacked solution in the coupled system (relative)", "",
        lambda r: f"{r['rel_resid']:.1e}")
    if notes:
        out += [""] + [f"- {n}" for n in notes]
    out += [
        "",
        "## Per-shell baseline (MOCAT-3 rule, radius b/2, chi_bar = 7%)",
        "",
        "| Shell centre [km] | Launch rate [/yr] | Upper bound [/yr] | Limited by | S | D | N |",
        "|---|---|---|---|---|---|---|",
    ]
    r = base["mocat3_half"]
    ub = upper_bound(GRID.centers_km)
    for k in range(GRID.n):
        out.append(
            f"| {GRID.centers_km[k]:.1f} | {fmt(r['lam'][k])} | {fmt(ub[k])} | {r['limits'][k]} | "
            f"{fmt(r['x'][S, k])} | {fmt(r['x'][D, k])} | {fmt(r['x'][N, k])} |"
        )
    path = REPO / "results" / "mocat3_comparison.md"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(out) + "\n", encoding="utf-8")
    print(path.read_text())
    return 0


if __name__ == "__main__":
    sys.exit(main())
