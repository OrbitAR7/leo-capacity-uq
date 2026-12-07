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
"""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np
from numpy.typing import NDArray
from scipy.integrate import solve_ivp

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
    "HistoricalSources",
    "yearly_f107",
    "historical_sources",
    "observed_stocks",
    "run",
]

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


def historical_sources(satcat: Catalogue, gcat: Catalogue, grid: ShellGrid, first: int, last: int,
                       min_event: int = 50) -> HistoricalSources:
    """Yearly launches and injected fragments per shell, from ``first`` to ``last`` inclusive."""
    years = np.arange(first, last + 1)
    K = grid.n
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

    shell = shell_index(grid, alt)
    out = {"S": np.zeros((years.size, K)), "D": np.zeros((years.size, K)), "N": np.zeros((years.size, K))}
    dropped = {}
    selections = {
        "S": leo & (gcat.kind == "P"),
        "D": leo & (gcat.kind == "R"),
        "N": leo & np.isin(gcat.kind, ["C", "D"]) & ~small,
    }
    for key, sel in selections.items():
        ok = sel & (shell >= 0)
        np.add.at(out[key], (yr[ok] - first, shell[ok]), 1.0)
        dropped[key] = int(np.sum(sel & (shell < 0)))
    small_per_year = np.array([np.sum(small & (yr == y)) for y in years], dtype=float)
    return HistoricalSources(years=years, launch_S=out["S"], launch_D=out["D"], injected_N=out["N"],
                             dropped=dropped, small_breakup_fragments=small_per_year)


def observed_stocks(gcat: Catalogue, grid: ShellGrid, years: NDArray[np.int_]) -> tuple[NDArray, NDArray]:
    """Year-end LEO stocks of intact objects (P, R) and debris (C, D) with mean altitude on the grid.

    GCAT separation dates and early-operations orbits.
    """
    canon = 0.5 * (gcat.perigee_km + gcat.apogee_km)
    on_grid = leo_mask(gcat) & (shell_index(grid, canon) >= 0)
    ends = np.array([f"{y}-12-31" for y in years], dtype="datetime64[D]")

    def count(mask):
        c, e = gcat.created[mask], gcat.ended[mask]
        return np.array([np.sum((c <= d) & (np.isnat(e) | (e > d))) for d in ends])

    return count(on_grid & np.isin(gcat.kind, ["P", "R"])), count(on_grid & np.isin(gcat.kind, ["C", "D"]))


def run(sources: HistoricalSources, grid: ShellGrid, v: dict[str, float], f107: dict[int, float],
        rule: str = "breakup_model", species: m.Species = MOCAT3_SPECIES) -> NDArray[np.float64]:
    """Integrate from 1 January of the first year to 31 December of the last.

    Forcing is constant within each calendar year, and the integration restarts
    at every year boundary. Returns the state at the end of each year, shape
    (Y, 3, K).

    Raises
    ------
    SimulationError
        If any year fails to integrate.
    """
    years = sources.years
    fmean = float(np.mean([f107[y] for y in years if y in f107]))
    sp = m.Species(species.mass_kg, species.radius_m,
                   (species.ballistic_m2_kg[0], v["ballistic_D"], v["ballistic_N"]), species.drag_free)
    p_hist, p_new = v["disposal_historical"], v["disposal_recent"]
    x = np.zeros(3 * grid.n)
    out = np.zeros((years.size, 3, grid.n))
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
        sol = solve_ivp(mod.rhs, (float(y), float(y) + 1.0), x, method="Radau", jac=mod.jacobian,
                        rtol=1e-6, atol=1e-4)
        if not sol.success:
            raise m.SimulationError(f"hindcast failed in {y}: {sol.message}")
        x = sol.y[:, -1]
        out[i] = x.reshape(3, grid.n)
    return out


def _constant(n_per_year: NDArray[np.float64]):
    src = np.zeros((3, n_per_year.size))
    src[N] = n_per_year
    return lambda t: src


def _constant_factor(f: float):
    return lambda t: f
