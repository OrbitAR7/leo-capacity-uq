"""Hindcast of the LEO population from 1957, driven by the catalogue's launch and breakup history.

Units: time in calendar years (t = 1957.0 is 1 January 1957), counts of
objects, F10.7 in solar flux units.

Forcing taken from the catalogues (data, not fitted):
- launches into S: payloads per year and shell. The shell is that of the
  current orbit for payloads still in orbit (SATCAT), otherwise of GCAT's
  early-operations orbit;
- launches into D: rocket stages per year and shell (GCAT early-operations
  orbit);
- injected fragments: every GCAT debris or component object (C or D) per
  year and shell, except fragments from breakups with fewer than
  ``min_event`` catalogued pieces. Those small breakups, and the debris they
  stand for, are what the explosion rate represents;
- solar activity: yearly mean observed F10.7 (CelesTrak SW-All.csv).

The model adds collisions, explosions at the prior rate, end of life with a
disposal fraction that moves from a historical value (to 2000) to a recent one
(from 2015), and drag.

Objects that stayed in orbit less than ``min_life_yr`` can be left out of the
forcing (and, in :func:`observed_flows`, of the observations). The rate
equations hold operating satellites drag-free and place every object at its
mean altitude, so they cannot represent objects that reenter within months of
launch; the calibration leaves them out on both sides.

:func:`run` can also return yearly flows: decays of rocket stages, of all
derelicts and of fragments, satellites disposed of, and explosion fragments
created, for comparison with :func:`observed_flows`.
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp
from scipy.linalg import expm

from . import model as m
from .catalogue import Catalogue, leo_mask
from .collisions import D, N, S
from .priors import Input
from .projection import MOCAT3_SPECIES
from .scenario import shell_index
from .shells import ShellGrid

__all__ = [
    "FRAGMENTATION_SUBTYPES",
    "HINDCAST_INPUTS",
    "FLOW_NAMES",
    "HistoricalSources",
    "ObservedFlows",
    "yearly_f107",
    "historical_sources",
    "observed_flows",
    "observed_stocks",
    "run",
]

#: Yearly flows returned by :func:`run` with ``flows=True``.
FLOW_NAMES = ("rocket_decays", "derelict_decays", "fragment_decays", "disposed", "explosion_fragments")

#: GCAT debris subtypes treated as fragmentation (propellant, battery, collision,
#: weapons test, destruct device, general, unknown, aerodynamic breakup).
FRAGMENTATION_SUBTYPES = ("P", "B", "I", "W", "Z", "G", "X", "Q")

HINDCAST_INPUTS: tuple[Input, ...] = (
    Input("fragment_scale", "Breakup-model fragment count multiplier", 0.5, 2.0, "log", "-",
          "As for the projection."),
    Input("ballistic_N", "Ballistic coefficient of fragments, B_N", 0.02, 0.2, "log", "m^2/kg",
          "As for the projection."),
    Input("ballistic_D", "Ballistic coefficient of derelicts, B_D", 0.005, 0.04, "log", "m^2/kg",
          "As for the projection."),
    Input("density_scale", "Density at mean solar activity relative to the exponential table", 0.5, 2.0, "log", "-",
          "As for the projection."),
    Input("f107_exponent", "Exponent k in density factor (F10.7 / mean F10.7)^k", 0.5, 1.5, "lin", "-",
          "Assumed."),
    Input("explosion_rate", "Explosion probability per derelict per year (small breakups only)", 4e-5, 2e-4, "log",
          "1/yr", "Derived from the catalogue: fragments of LEO breakups with fewer than 50 catalogued pieces, which "
          "are not injected, number 41.5 a year in 1970-1989, 26.1 in 1990-2005 and 42.5 in 2006-2025. Divided by "
          "238.9 fragments per explosion and the derelicts of a run at mid-range inputs, the rate is 1.9e-4, "
          "5.8e-5 and 7.5e-5 in those periods."),
    Input("lifetime", "Operational lifetime of satellites", 5.0, 10.0, "lin", "yr", "As for the projection."),
    Input("disposal_historical", "Disposal fraction up to 2000", 0.0, 0.3, "lin", "-",
          "Assumed: little deliberate end-of-life disposal before the first mitigation guidelines (IADC, 2002)."),
    Input("disposal_recent", "Disposal fraction from 2015", 0.2, 0.9, "lin", "-",
          "Assumed, from ESA Space Environment Report 2026: over the last decade 5-50% of payloads in LEO orbits that "
          "do not decay within 25 years disposed of themselves successfully, and most small payloads in low orbits "
          "make no attempt (p. 6); the share rises as constellation satellites, which de-orbit by manoeuvre, "
          "dominate retirements after 2019 (p. 8), toward the 90% target (p. 6)."),
    Input("alpha_active", "Fraction of collisions with derelicts or fragments not avoided", 0.02, 0.5, "log", "-",
          "As for the projection."),
    Input("alpha_active_pair", "Fraction of collisions between active satellites not avoided", 1e-4, 1e-2, "log",
          "-", "As for the projection."),
)


def yearly_f107(path: str | Path) -> dict[int, float]:
    """Yearly mean of daily observed F10.7 (types OBS and INT) [sfu], keyed by year."""
    sums: dict[int, list[float]] = {}
    with open(path, newline="") as fh:
        for r in csv.DictReader(fh):
            if r["F10.7_DATA_TYPE"] not in ("OBS", "INT") or not r["F10.7_OBS"]:
                continue
            sums.setdefault(int(r["DATE"][:4]), []).append(float(r["F10.7_OBS"]))
    return {y: float(np.mean(v)) for y, v in sorted(sums.items())}


@dataclass(frozen=True)
class HistoricalSources:
    """Objects added per calendar year and shell.

    Attributes
    ----------
    years : ndarray of int, shape (Y,)
    launch_S, launch_D, injected_N : ndarray, shape (Y, K)
        Objects per year.
    dropped : dict
        Objects left out because their mean altitude is outside the grid.
    small_breakup_fragments : ndarray, shape (Y,)
        LEO fragments from breakups below the event threshold (not injected).
    """

    years: NDArray[np.int64]
    launch_S: NDArray[np.float64]
    launch_D: NDArray[np.float64]
    injected_N: NDArray[np.float64]
    dropped: dict
    small_breakup_fragments: NDArray[np.float64]


def _year(dates: NDArray[np.datetime64]) -> NDArray[np.int64]:
    return dates.astype("datetime64[Y]").astype(np.int64) + 1970


def _transient(cat: Catalogue, min_life_yr: float) -> NDArray[np.bool_]:
    """Objects that left orbit less than ``min_life_yr`` after they were created."""
    if min_life_yr <= 0:
        return np.zeros(len(cat), bool)
    ended = ~np.isnat(cat.ended)
    life = np.full(len(cat), np.inf)
    life[ended] = (cat.ended[ended] - cat.created[ended]).astype("timedelta64[D]").astype(float) / 365.25
    return life < min_life_yr


@dataclass(frozen=True)
class _Selection:
    year: NDArray[np.int64]  # creation year of every object
    shell: NDArray[np.int64]  # shell of every object (-1 off the grid)
    forced: dict  # "S", "D", "N" -> mask of objects in the forcing
    small: NDArray[np.bool_]  # fragments of small breakups (not forced)


def _select(satcat: Catalogue, gcat: Catalogue, grid: ShellGrid, first: int, last: int, min_event: int,
            min_life_yr: float) -> _Selection:
    yr = _year(gcat.created)
    leo = leo_mask(gcat) & (yr >= first) & (yr <= last)
    canon = 0.5 * (gcat.perigee_km + gcat.apogee_km)

    # Current SATCAT orbit for payloads still in orbit.
    sat_alt = 0.5 * (satcat.perigee_km + satcat.apogee_km)
    alive = {int(n): float(a) for n, a, e in zip(satcat.number, sat_alt, satcat.ended) if np.isnat(e)}
    alt = canon.copy()
    for k in np.flatnonzero(leo & (gcat.kind == "P") & (gcat.number > 0)):
        a = alive.get(int(gcat.number[k]))
        if a is not None and np.isfinite(a):
            alt[k] = a

    # Small fragmentation groups (parent, day) are not injected.
    frag = leo & (gcat.kind == "D") & np.isin(gcat.subtype, FRAGMENTATION_SUBTYPES)
    groups: dict[tuple[str, np.datetime64], list[int]] = {}
    for k in np.flatnonzero(frag):
        groups.setdefault((gcat.parent[k], gcat.created[k]), []).append(k)
    small = np.zeros(len(gcat), bool)
    for members in groups.values():
        if len(members) < min_event:
            small[members] = True

    keep = ~_transient(gcat, min_life_yr)
    forced = {
        "S": leo & (gcat.kind == "P") & keep,
        "D": leo & (gcat.kind == "R") & keep,
        "N": leo & np.isin(gcat.kind, ["C", "D"]) & ~small & keep,
    }
    return _Selection(year=yr, shell=shell_index(grid, alt), forced=forced, small=small)


def historical_sources(satcat: Catalogue, gcat: Catalogue, grid: ShellGrid, first: int, last: int,
                       min_event: int = 50, min_life_yr: float = 0.0) -> HistoricalSources:
    """Yearly launches and injected fragments per shell, from ``first`` to ``last`` inclusive.

    Objects that left orbit less than ``min_life_yr`` after they were created
    are left out (none by default).
    """
    years = np.arange(first, last + 1)
    sel = _select(satcat, gcat, grid, first, last, min_event, min_life_yr)
    yr, shell = sel.year, sel.shell
    out = {key: np.zeros((years.size, grid.n)) for key in ("S", "D", "N")}
    dropped = {}
    for key, mask in sel.forced.items():
        ok = mask & (shell >= 0)
        np.add.at(out[key], (yr[ok] - first, shell[ok]), 1.0)
        dropped[key] = int(np.sum(mask & (shell < 0)))
    small_per_year = np.array([np.sum(sel.small & (yr == y)) for y in years], dtype=float)
    return HistoricalSources(years=years, launch_S=out["S"], launch_D=out["D"], injected_N=out["N"],
                             dropped=dropped, small_breakup_fragments=small_per_year)


@dataclass(frozen=True)
class ObservedFlows:
    """Catalogued flows per calendar year, for the objects the hindcast represents.

    Attributes
    ----------
    years : ndarray of int, shape (Y,)
    rocket_decays : ndarray, shape (Y,)
        Rocket stages in the forcing that left orbit that year.
    payload_decays : ndarray, shape (Y,)
        Payloads in the forcing that left orbit (decayed, deorbited or landed).
    fragment_decays : ndarray, shape (Y,)
        Debris and components in the forcing, and fragments of small breakups
        on the grid, that left orbit.
    small_breakup_fragments : ndarray, shape (Y,)
        Fragments of small breakups on the grid created that year, which the
        explosion rate stands for.
    """

    years: NDArray[np.int64]
    rocket_decays: NDArray[np.float64]
    payload_decays: NDArray[np.float64]
    fragment_decays: NDArray[np.float64]
    small_breakup_fragments: NDArray[np.float64]


def observed_flows(satcat: Catalogue, gcat: Catalogue, grid: ShellGrid, first: int, last: int,
                   min_event: int = 50, min_life_yr: float = 0.0) -> ObservedFlows:
    """Yearly decays and small-breakup fragments, selected as in :func:`historical_sources`.

    Fragments of small breakups are counted whatever their orbital life, because
    the model creates them by explosions and decays them by its own drag.
    """
    years = np.arange(first, last + 1)
    sel = _select(satcat, gcat, grid, first, last, min_event, min_life_yr)
    ended = ~np.isnat(gcat.ended)
    end_year = np.where(ended, _year(np.where(ended, gcat.ended, gcat.created)), -1)
    on_grid = sel.shell >= 0
    small = sel.small & on_grid

    def decays(mask):
        e = end_year[mask & ended]
        return np.array([np.sum(e == y) for y in years], dtype=float)

    return ObservedFlows(
        years=years,
        rocket_decays=decays(sel.forced["D"] & on_grid),
        payload_decays=decays(sel.forced["S"] & on_grid),
        fragment_decays=decays((sel.forced["N"] & on_grid) | small),
        small_breakup_fragments=np.array([np.sum(small & (sel.year == y)) for y in years], dtype=float),
    )


def observed_stocks(gcat: Catalogue, grid: ShellGrid, years: NDArray[np.int_], min_life_yr: float = 0.0
                    ) -> tuple[NDArray, NDArray]:
    """Year-end LEO stocks of intact objects (P, R) and debris (C, D) with mean altitude on the grid.

    GCAT separation dates and early-operations orbits. Objects that stayed in
    orbit less than ``min_life_yr`` are left out (none by default).
    """
    canon = 0.5 * (gcat.perigee_km + gcat.apogee_km)
    on_grid = leo_mask(gcat) & (shell_index(grid, canon) >= 0) & ~_transient(gcat, min_life_yr)
    ends = np.array([f"{y}-12-31" for y in years], dtype="datetime64[D]")

    def count(mask):
        c, e = gcat.created[mask], gcat.ended[mask]
        return np.array([np.sum((c <= d) & (np.isnat(e) | (e > d))) for d in ends])

    return count(on_grid & np.isin(gcat.kind, ["P", "R"])), count(on_grid & np.isin(gcat.kind, ["C", "D"]))


def run(sources: HistoricalSources, grid: ShellGrid, v: dict[str, float], f107: dict[int, float],
        rule: str = "breakup_model", species: m.Species = MOCAT3_SPECIES, flows: bool = False,
        until: int | None = None):
    """Integrate from 1 January of the first year to 31 December of the last.

    Forcing is constant within each calendar year, and the integration restarts
    at every year boundary. Returns the state at the end of each year, shape
    (Y, 3, K), where Y runs to ``until`` (default: the last year of the
    sources).

    With ``flows=True``, returns ``(states, flows)``, where ``flows`` maps each
    name in :data:`FLOW_NAMES` to an array of shape (Y,) of objects per year:

    - ``rocket_decays``: rocket stages leaving the lowest shell. Rocket stages
      are followed by a separate linear tracer with the derelicts' drag and
      explosion loss; collisions, which remove a negligible share of them, are
      left out of the tracer;
    - ``derelict_decays``, ``fragment_decays``: D and N leaving the lowest shell;
    - ``disposed``: satellites removed at end of life;
    - ``explosion_fragments``: fragments created by explosions.

    Raises
    ------
    SimulationError
        If any year fails to integrate.
    """
    years = sources.years
    if until is not None:
        years = years[years <= until]
    fmean = float(np.mean([f107[y] for y in sources.years if y in f107]))
    sp = m.Species(species.mass_kg, species.radius_m,
                   (species.ballistic_m2_kg[0], v["ballistic_D"], v["ballistic_N"]), species.drag_free)
    p_hist, p_new = v["disposal_historical"], v["disposal_recent"]
    K = grid.n
    n = 3 * K
    n_acc = len(FLOW_NAMES) - 1 if flows else 0
    x = np.zeros(n + n_acc)
    rockets = np.zeros(K)
    out = np.zeros((years.size, 3, K))
    acc = np.zeros((years.size, len(FLOW_NAMES)))
    for i, y in enumerate(years):
        f = (f107.get(int(y), fmean) / fmean) ** v["f107_exponent"] * v["density_scale"]
        w = min(max((y - 2000) / 15.0, 0.0), 1.0)
        params = m.ModelParameters(
            shells=grid, species=sp, launch_S=sources.launch_S[i], launch_D=sources.launch_D[i],
            external=_constant(sources.injected_N[i]), lifetime_yr=v["lifetime"],
            disposal_fraction=(1 - w) * p_hist + w * p_new, alpha_active=v["alpha_active"],
            alpha_active_pair=v["alpha_active_pair"], explosion_rate_per_yr=v["explosion_rate"],
            fragment_scale=v["fragment_scale"], collision_rule=rule, density_factor=_constant_factor(f),
        )
        mod = m.SourceSinkModel(params)
        if flows:
            fun, jac = _with_flows(mod)
            x[n:] = 0.0
        else:
            fun, jac = mod.rhs, mod.jacobian
        sol = solve_ivp(fun, (float(y), float(y) + 1.0), x, method="Radau", jac=jac, rtol=1e-6, atol=1e-4)
        if not sol.success:
            raise m.SimulationError(f"hindcast failed in {y}: {sol.message}")
        x = sol.y[:, -1]
        out[i] = x[:n].reshape(3, K)
        if flows:
            rockets, acc[i, 0] = _rocket_tracer(mod, rockets, sources.launch_D[i])
            acc[i, 1:] = x[n:]
    if not flows:
        return out
    return out, {name: acc[:, j] for j, name in enumerate(FLOW_NAMES)}


def _with_flows(mod: m.SourceSinkModel):
    """Right-hand side and Jacobian with four accumulators appended.

    Accumulators, in order: D and N leaving the lowest shell, satellites
    disposed of, explosion fragments created. All are linear in the state.
    """
    K, n = mod.K, mod.n_state
    G = np.zeros((4, n))
    d = mod.drag_rates(0.0)  # constant within the year
    G[0, D * K] = d[D, 0]
    G[1, N * K] = d[N, 0]
    G[2, S * K:S * K + K] = mod.disposal(0.0) / mod.params.lifetime_yr
    G[3, D * K:D * K + K] = mod.explosion_fragments() * mod.params.explosion_rate_per_yr

    def fun(t, y):
        return np.concatenate([mod.rhs(t, y[:n]), G @ y[:n]])

    def jac(t, y):
        J = np.zeros((n + 4, n + 4))
        J[:n, :n] = mod.jacobian(t, y[:n])
        J[n:, :n] = G
        return J

    return fun, jac


def _rocket_tracer(mod: m.SourceSinkModel, r0: NDArray[np.float64], launches: NDArray[np.float64]):
    """Rocket stages per shell after one year, and how many left the lowest shell.

    Solves r' = A r + b exactly, with A the derelicts' drag (out of each shell
    and into the one below) and explosion loss, and b the year's launches.
    """
    K = mod.K
    d = mod.drag_rates(0.0)[D]
    M = np.zeros((K + 2, K + 2))  # state: r (K), decays so far, constant 1
    M[np.arange(K), np.arange(K)] = -(d + mod.params.explosion_rate_per_yr)
    M[np.arange(K - 1), np.arange(1, K)] = d[1:]
    M[:K, K + 1] = launches
    M[K, 0] = d[0]
    z = expm(M) @ np.concatenate([r0, [0.0, 1.0]])
    return z[:K], z[K]


def _constant(n_per_year: NDArray[np.float64]):
    src = np.zeros((3, n_per_year.size))
    src[N] = n_per_year
    return lambda t: src


def _constant_factor(f: float):
    return lambda t: f
