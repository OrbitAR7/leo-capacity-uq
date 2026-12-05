"""Static exponential atmosphere.

Units: altitude in km above a spherical Earth, density in kg m^-3.

The table is the exponential model of Vallado, *Fundamentals of Astrodynamics
and Applications*, 4th ed. (2013), Table 8-4, built from the U.S. Standard
Atmosphere 1976 and CIRA-72. Values were checked against an independent
transcription (SatelliteToolboxAtmosphericModels.jl, ``src/exponential/constants.jl``,
which cites the same book) on 2026-12-04. Above 1000 km the last layer is used.
The 4th-edition table number is the one D'Ambrosio et al. (2022, Eq. 15) cite
for the same model.
"""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray

__all__ = ["BASE_ALTITUDE_KM", "NOMINAL_DENSITY", "SCALE_HEIGHT_KM", "exponential_density"]

#: Base altitude of each layer [km].
BASE_ALTITUDE_KM = np.array([
    0, 25, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130, 140, 150, 180, 200,
    250, 300, 350, 400, 450, 500, 600, 700, 800, 900, 1000,
], dtype=float)

#: Nominal density at the base of each layer [kg m^-3].
NOMINAL_DENSITY = np.array([
    1.225, 3.899e-2, 1.774e-2, 3.972e-3, 1.057e-3, 3.206e-4, 8.770e-5, 1.905e-5,
    3.396e-6, 5.297e-7, 9.661e-8, 2.438e-8, 8.484e-9, 3.845e-9, 2.070e-9,
    5.464e-10, 2.789e-10, 7.248e-11, 2.418e-11, 9.518e-12, 3.725e-12, 1.585e-12,
    6.967e-13, 1.454e-13, 3.614e-14, 1.170e-14, 5.245e-15, 3.019e-15,
])

#: Scale height of each layer [km].
SCALE_HEIGHT_KM = np.array([
    7.249, 6.349, 6.682, 7.554, 8.382, 7.714, 6.549, 5.799, 5.382, 5.877, 7.263,
    9.473, 12.636, 16.149, 22.523, 29.740, 37.105, 45.546, 53.628, 53.298,
    58.515, 60.828, 63.822, 71.835, 88.667, 124.64, 181.05, 268.00,
])


def exponential_density(altitude_km: ArrayLike) -> NDArray[np.float64]:
    """Atmospheric density from the static exponential model.

    rho(h) = rho0_i exp(-(h - h0_i) / H_i) for the layer i with
    h0_i <= h < h0_{i+1} (Vallado 2013, Table 8-4).

    Parameters
    ----------
    altitude_km : array_like
        Altitude above the spherical Earth [km], >= 0.

    Returns
    -------
    ndarray
        Density [kg m^-3], same shape as ``altitude_km``.

    Raises
    ------
    ValueError
        If any altitude is negative.
    """
    h = np.asarray(altitude_km, dtype=float)
    if np.any(h < 0):
        raise ValueError("altitude must be non-negative")
    i = np.searchsorted(BASE_ALTITUDE_KM, h, side="right") - 1
    return NOMINAL_DENSITY[i] * np.exp(-(h - BASE_ALTITUDE_KM[i]) / SCALE_HEIGHT_KM[i])
