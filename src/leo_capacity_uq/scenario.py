"""Present-day population and recent launch rates per shell, from the catalogues.

Units: counts per shell, launch rates in objects per year, altitudes in km.

Species mapping:
- S: payloads that SATCAT lists as operational (OPS_STATUS_CODE +, P, B, S, X);
- D: other payloads and rocket stages;
- N: debris (SATCAT DEB and UNK), including mission-related objects.

An object is assigned to the shell containing its mean altitude
(perigee + apogee) / 2. Objects whose mean altitude lies outside the grid are
left out and counted separately.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

from .catalogue import Catalogue, catalogue_epoch, leo_mask
from .collisions import D, N, S
from .shells import ShellGrid

__all__ = ["Binned", "CONSTELLATION_NAMES", "shell_index", "initial_population", "recent_launch_rates",
           "constellation_share", "is_constellation"]

#: Name prefixes of the large broadband constellations whose satellites carry
#: propulsion and are planned to leave orbit by manoeuvre: SpaceX Starlink,
#: OneWeb, Amazon Kuiper, Qianfan and Guowang (catalogued as HULIANWANG).
CONSTELLATION_NAMES = ("STARLINK", "ONEWEB", "KUIPER", "QIANFAN", "HULIANWANG")


@dataclass(frozen=True)
class Binned:
    """Counts per species and shell, with the number left out of the grid.

    Attributes
    ----------
    x : ndarray, shape (3, K)
        Counts (or rates) of S, D, N per shell.
    outside : ndarray, shape (3,)
        Objects of each species whose mean altitude is outside the grid.
    """

    x: NDArray[np.float64]
    outside: NDArray[np.float64]


def shell_index(grid: ShellGrid, altitude_km: NDArray[np.float64]) -> NDArray[np.int64]:
    """Index of the shell containing each altitude, or -1 outside the grid."""
    h = np.asarray(altitude_km, float)
    k = np.searchsorted(grid.edges_km, h, side="right") - 1
    k[(h < grid.edges_km[0]) | (h >= grid.edges_km[-1]) | ~np.isfinite(h)] = -1
    return k


def _bin(grid: ShellGrid, species: NDArray[np.int64], alt: NDArray[np.float64], weight: float = 1.0) -> Binned:
    k = shell_index(grid, alt)
    x = np.zeros((3, grid.n))
    outside = np.zeros(3)
    for s in (S, D, N):
        sel = species == s
        np.add.at(x[s], k[sel & (k >= 0)], weight)
        outside[s] = weight * np.sum(sel & (k < 0))
    return Binned(x=x, outside=outside)


def initial_population(satcat: Catalogue, grid: ShellGrid, date: np.datetime64) -> Binned:
    """S, D, N per shell at ``date`` from SATCAT (latest orbits).

    Counts objects in LEO that were launched by ``date``, had not decayed by
    then, and had been catalogued by then (catalogue date estimated from the
    catalogue number).
    """
    d = np.datetime64(date, "D")
    on = (satcat.created <= d) & (np.isnat(satcat.ended) | (satcat.ended > d))
    on &= leo_mask(satcat) & (catalogue_epoch(satcat) <= d)
    species = np.full(len(satcat), -1)
    species[(satcat.kind == "P") & satcat.active] = S
    species[((satcat.kind == "P") & ~satcat.active) | (satcat.kind == "R")] = D
    species[np.isin(satcat.kind, ["D", "U", "C"])] = N
    alt = 0.5 * (satcat.perigee_km + satcat.apogee_km)
    return _bin(grid, np.where(on, species, -1), alt)


def _recent_payloads(satcat: Catalogue, first_year: int, last_year: int):
    ys = satcat.launched.astype("datetime64[Y]").astype(int) + 1970
    pay = leo_mask(satcat) & (satcat.kind == "P") & (ys >= first_year) & (ys <= last_year)
    return pay, pay & np.isnat(satcat.ended)


def is_constellation(cat: Catalogue) -> NDArray[np.bool_]:
    """Objects whose name starts with one of :data:`CONSTELLATION_NAMES`."""
    upper = np.char.upper(cat.name.astype(str))
    out = np.zeros(len(cat), dtype=bool)
    for prefix in CONSTELLATION_NAMES:
        out |= np.char.startswith(upper, prefix)
    return out


def constellation_share(satcat: Catalogue, grid: ShellGrid, first_year: int, last_year: int
                        ) -> NDArray[np.float64]:
    """Share of the payload launch stream in each shell that belongs to a large constellation.

    Uses the payloads of :func:`recent_launch_rates` (launched into LEO in
    ``first_year``..``last_year``, still in orbit, binned by current orbit),
    so the share weights the launch rate per shell. Shells that receive no
    payloads get share 0.

    Returns
    -------
    ndarray, shape (K,)
    """
    _, alive = _recent_payloads(satcat, first_year, last_year)
    k = shell_index(grid, 0.5 * (satcat.perigee_km + satcat.apogee_km))
    con = is_constellation(satcat)
    total = np.zeros(grid.n)
    part = np.zeros(grid.n)
    sel = alive & (k >= 0)
    np.add.at(total, k[sel], 1.0)
    np.add.at(part, k[sel & con], 1.0)
    return np.divide(part, total, out=np.zeros(grid.n), where=total > 0)


def recent_launch_rates(satcat: Catalogue, gcat: Catalogue, grid: ShellGrid, first_year: int, last_year: int
                        ) -> Binned:
    """Mean yearly launches into S (payloads) and D (rocket stages) per shell.

    Payloads: the number launched into LEO in ``first_year``..``last_year``
    (SATCAT launch dates and latest or last orbits), divided among shells in
    proportion to the operating altitudes of those still in orbit at the
    snapshot. GCAT's early-operations orbit is not used for payloads, because
    for constellations it is the insertion orbit, well below the operating
    shell.

    Rocket stages: GCAT stages created in those years with a LEO canonical
    orbit, binned by its mean altitude (stages do not manoeuvre after release).

    Returned rates are per year; N is zero.
    """
    years = last_year - first_year + 1
    pay, alive = _recent_payloads(satcat, first_year, last_year)
    alt_s = 0.5 * (satcat.perigee_km + satcat.apogee_km)
    k = shell_index(grid, alt_s[alive])
    x = np.zeros((3, grid.n))
    np.add.at(x[S], k[k >= 0], 1.0)
    rate = pay.sum() / years
    inside = np.mean(k >= 0) if k.size else 0.0
    x[S] *= rate * inside / max(x[S].sum(), 1.0)
    yg = gcat.created.astype("datetime64[Y]").astype(int) + 1970
    rb = leo_mask(gcat) & (gcat.kind == "R") & (yg >= first_year) & (yg <= last_year)
    kr = shell_index(grid, 0.5 * (gcat.perigee_km + gcat.apogee_km)[rb])
    np.add.at(x[D], kr[kr >= 0], 1.0 / years)
    outside = np.array([rate * (1.0 - inside), np.sum(kr < 0) / years, 0.0])
    return Binned(x=x, outside=outside)
