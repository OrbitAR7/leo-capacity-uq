"""Altitude shells.

Units: km. Altitudes are above a spherical Earth of radius
:data:`leo_capacity_uq.constants.R_EARTH_KM`.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .constants import R_EARTH_KM

__all__ = ["ShellGrid"]


@dataclass(frozen=True)
class ShellGrid:
    """Contiguous altitude shells defined by their edges.

    Parameters
    ----------
    edges_km : array_like
        Strictly increasing shell edges [km], length n_shells + 1. Shell 0 is
        the lowest.
    """

    edges_km: NDArray[np.float64]
    centers_km: NDArray[np.float64] = field(init=False, repr=False)
    widths_km: NDArray[np.float64] = field(init=False, repr=False)
    volumes_km3: NDArray[np.float64] = field(init=False, repr=False)

    def __init__(self, edges_km: ArrayLike):
        e = np.asarray(edges_km, dtype=float).copy()
        if e.ndim != 1 or e.size < 2:
            raise ValueError("edges_km must be a 1-D array with at least two entries")
        if np.any(np.diff(e) <= 0):
            raise ValueError("edges_km must be strictly increasing")
        if e[0] < 0:
            raise ValueError("edges_km must be non-negative")
        e.setflags(write=False)
        object.__setattr__(self, "edges_km", e)
        c = 0.5 * (e[:-1] + e[1:])
        w = np.diff(e)
        r = R_EARTH_KM + e
        v = 4.0 / 3.0 * np.pi * (r[1:] ** 3 - r[:-1] ** 3)
        for name, arr in (("centers_km", c), ("widths_km", w), ("volumes_km3", v)):
            arr.setflags(write=False)
            object.__setattr__(self, name, arr)

    @classmethod
    def uniform(cls, h_min_km: float, h_max_km: float, n_shells: int) -> "ShellGrid":
        """``n_shells`` shells of equal width between ``h_min_km`` and ``h_max_km``."""
        if n_shells < 1:
            raise ValueError("n_shells must be at least 1")
        return cls(np.linspace(h_min_km, h_max_km, n_shells + 1))

    @property
    def n(self) -> int:
        """Number of shells."""
        return self.centers_km.size

    def __eq__(self, other: object) -> bool:
        return isinstance(other, ShellGrid) and np.array_equal(self.edges_km, other.edges_km)

    def __hash__(self) -> int:
        return hash(self.edges_km.tobytes())
