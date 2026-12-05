"""Physical constants and unit conversions, each defined once with its source.

Units are stated in each name's comment. The model works in km, years, kg and
m^2; drag is evaluated in SI and converted once (see :mod:`leo_capacity_uq.model`).
"""

from __future__ import annotations

__all__ = ["MU_EARTH_M3_S2", "R_EARTH_KM", "SECONDS_PER_YEAR", "KM_PER_M"]

#: Earth's gravitational parameter [m^3 s^-2]. WGS 84 value,
#: NIMA TR8350.2, 3rd ed. (2000), Table 3.1.
MU_EARTH_M3_S2 = 3.986004418e14

#: Earth's equatorial radius [km]. WGS 84 semi-major axis, NIMA TR8350.2,
#: 3rd ed. (2000), Table 3.1. Altitudes in this package are above this radius
#: (spherical Earth).
R_EARTH_KM = 6378.137

#: Seconds in a Julian year [s] (365.25 days of 86400 s; IAU definition).
SECONDS_PER_YEAR = 365.25 * 86400.0

#: Kilometres per metre.
KM_PER_M = 1.0e-3
