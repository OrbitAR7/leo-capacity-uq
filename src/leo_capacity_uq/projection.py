"""Projection runs from the present-day population, with the outputs used in the sensitivity study.

Units: years from the start of the projection, counts of objects.

Outputs of :func:`run`, in the order of :func:`output_names`:
- for each horizon in :data:`HORIZONS`: log10(1 + N) for each altitude band
  in :data:`BANDS_KM`, then log10(1 + total N);
- the time for the total number of fragments to double [yr], set to the
  run length when it does not double (censored).

End-of-life disposal in shell k is P_M,k = c_k P_con + (1 - c_k) P_other,
where c_k is the share of the payload launch stream into shell k that belongs
to a large constellation (:func:`leo_capacity_uq.scenario.constellation_share`).
Both kinds of satellite have the same lifetime and collision properties, so
when the mix in each shell follows the launch stream this equals tracking the
two kinds separately.

The density multiplier is f(t) = s (1 + A cos(2 pi (t + 1) / 11)), with t in
years from 1 January 2026, which puts the last solar maximum at the start of
2025 and repeats it every 11 years.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from numpy.typing import NDArray

from . import model as m
from .collisions import N
from .shells import ShellGrid

__all__ = ["BANDS_KM", "HORIZONS", "AddedFleet", "Setup", "added_launches", "output_names", "parameters", "run",
           "MOCAT3_SPECIES"]

BANDS_KM = ((200.0, 500.0), (500.0, 700.0), (700.0, 900.0), (900.0, 1200.0), (1200.0, 2000.0))
HORIZONS = (50.0, 100.0, 200.0)

#: Mean species properties of D'Ambrosio et al. (2022), Table 3, with C_D = 2.2;
#: collision radius is half the listed diameter. B is replaced per run.
MOCAT3_SPECIES = m.Species(mass_kg=(223.0, 223.0, 0.64), radius_m=(0.745, 0.745, 0.09),
                           ballistic_m2_kg=(0.01718, 0.01718, 0.06875))


@dataclass(frozen=True)
class AddedFleet:
    """Satellites launched in addition to the 2021-2025 rate: a launch scenario.

    ``n`` satellites are deployed at a constant rate over the first ``years``
    years of the projection, spread over the shells in proportion to
    ``weights``; afterwards they are replaced as they retire, at ``n`` divided
    by the operational lifetime, so the added fleet tends to ``n``. They are
    treated as constellation satellites: they leave service like other
    satellites and are disposed of with the constellation disposal fraction.

    Attributes
    ----------
    n : float
        Satellites in the added fleet.
    weights : ndarray, shape (K,)
        Share of the fleet in each shell (normalised to sum to 1).
    years : float
        Deployment time [yr] from the start of the projection.
    """

    n: float
    weights: NDArray[np.float64]
    years: float


def added_launches(fleet: AddedFleet, lifetime: float, t: float) -> NDArray[np.float64]:
    """Launch rate of an added fleet in each shell at time t [satellites/yr]."""
    w = np.asarray(fleet.weights, float)
    w = w / w.sum()
    rate = fleet.n / fleet.years if t < fleet.years else fleet.n / lifetime
    return rate * w


@dataclass(frozen=True)
class Setup:
    """Fixed parts of a projection.

    Attributes
    ----------
    grid : ShellGrid
    x0 : ndarray, shape (3, K)
        Initial population.
    launch_S, launch_D : ndarray, shape (K,)
        Constant launch rates [1/yr].
    constellation_share : ndarray, shape (K,), optional
        Share c_k of the payload launch stream that belongs to a large
        constellation; zero everywhere if not given.
    rule : str
        Collision outcome rule.
    species : Species
        Masses and radii (ballistic coefficients are replaced per run).
    years : float
        Run length.
    runaway_cap : float
        Total object count at which a run is stopped and marked as runaway.
    added : tuple of AddedFleet
        Launch scenario: fleets launched on top of the 2021-2025 rate. Empty
        (the default) is the study's constant-launch scenario.
    """

    grid: ShellGrid
    x0: NDArray[np.float64]
    launch_S: NDArray[np.float64]
    launch_D: NDArray[np.float64]
    constellation_share: NDArray[np.float64] | None = None
    rule: str = "breakup_model"
    species: m.Species = MOCAT3_SPECIES
    years: float = 200.0
    runaway_cap: float = 1e8
    added: tuple[AddedFleet, ...] = ()


def output_names() -> list[str]:
    names = []
    for h in HORIZONS:
        names += [f"log10N_{int(a)}-{int(b)}km_{int(h)}yr" for a, b in BANDS_KM] + [f"log10N_total_{int(h)}yr"]
    return names + ["doubling_time_yr"]


def parameters(setup: Setup, v: dict[str, float]) -> m.ModelParameters:
    """Model parameters for one set of input values (names as in :mod:`leo_capacity_uq.priors`)."""
    sp = setup.species
    species = replace(sp, ballistic_m2_kg=(sp.ballistic_m2_kg[0], v["ballistic_D"], v["ballistic_N"]))
    s, a = v["density_scale"], v["solar_amplitude"]
    c = np.zeros(setup.grid.n) if setup.constellation_share is None else np.asarray(setup.constellation_share)
    disposal = c * v["disposal_constellation"] + (1.0 - c) * v["disposal_other"]
    launch_S, disposal_fraction = setup.launch_S, disposal
    if setup.added:
        base = np.asarray(setup.launch_S, float)
        tau, p_con = v["lifetime"], v["disposal_constellation"]

        def extra(t: float) -> NDArray[np.float64]:
            return sum((added_launches(f, tau, t) for f in setup.added), np.zeros(setup.grid.n))

        def launch_S(t: float) -> NDArray[np.float64]:
            return base + extra(t)

        def disposal_fraction(t: float) -> NDArray[np.float64]:
            # Each shell's disposal fraction weights the base and added launch streams.
            e = extra(t)
            total = base + e
            mixed = (base * disposal + e * p_con) / np.where(total > 0, total, 1.0)
            return np.where(total > 0, mixed, disposal)

    return m.ModelParameters(
        shells=setup.grid, species=species, launch_S=launch_S, launch_D=setup.launch_D,
        lifetime_yr=v["lifetime"], disposal_fraction=disposal_fraction,
        alpha_active=v["alpha_active"], alpha_active_pair=v["alpha_active_pair"],
        explosion_rate_per_yr=v["explosion_rate"], fragment_scale=v["fragment_scale"],
        collision_rule=setup.rule, mocat3_delta=v.get("delta", 10.0),
        density_factor=lambda t: s * (1.0 + a * np.cos(2.0 * np.pi * (t + 1.0) / 11.0)),
    )


def _band_sums(grid: ShellGrid, n: NDArray[np.float64]) -> NDArray[np.float64]:
    c = grid.centers_km
    return np.array([n[..., (c >= lo) & (c < hi)].sum(axis=-1) for lo, hi in BANDS_KM])


def run(setup: Setup, v: dict[str, float]) -> tuple[NDArray[np.float64], bool]:
    """Run one projection and return (outputs, runaway).

    A run whose total count reaches ``runaway_cap`` is stopped; outputs at
    later horizons are those at the stopping time, so they are lower bounds.

    Raises
    ------
    SimulationError
        If the integration fails for another reason.
    """
    mod = m.SourceSinkModel(parameters(setup, v))
    n_state = mod.n_state

    def cap(t, y):
        return np.sum(y[:n_state]) - setup.runaway_cap

    cap.terminal = True
    t_eval = np.arange(0.0, setup.years + 0.5, 1.0)
    from scipy.integrate import solve_ivp

    sol = solve_ivp(mod.rhs, (0.0, setup.years), setup.x0.ravel(), method="Radau", jac=mod.jacobian,
                    t_eval=t_eval, rtol=1e-6, atol=1e-3, events=cap)
    if sol.status == -1:
        raise m.SimulationError(f"integration failed: {sol.message}")
    runaway = sol.status == 1
    x = sol.y.T.reshape(-1, 3, setup.grid.n)
    frag = x[:, N, :]
    out = []
    for h in HORIZONS:
        k = min(int(np.searchsorted(sol.t, h)), len(sol.t) - 1)
        bands = _band_sums(setup.grid, frag[k])
        out += list(np.log10(1.0 + bands)) + [np.log10(1.0 + frag[k].sum())]
    total = frag.sum(axis=1)
    target = 2.0 * total[0]
    above = np.flatnonzero(total >= target)
    if above.size == 0:
        t2 = setup.years
    else:
        j = above[0]
        t2 = float(np.interp(target, total[j - 1:j + 1], sol.t[j - 1:j + 1])) if j > 0 else 0.0
    out.append(t2)
    return np.array(out), bool(runaway)
