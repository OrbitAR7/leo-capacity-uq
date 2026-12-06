"""Ranges of the uncertain inputs used before calibration.

Every input is independent and uniform on its range, or on the logarithm of
its range ("log"). The ranges are stated with their basis in ``source``. Where
no published range was found the range is an assumption and says so; these
ranges set the scale of the sensitivity indices and are themselves part of
what the calibration will revisit.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import NDArray

__all__ = ["Input", "PROJECTION_INPUTS", "MOCAT3_DELTA", "to_physical"]


@dataclass(frozen=True)
class Input:
    """One uncertain input.

    Attributes
    ----------
    name : str
        Identifier used in code and tables.
    label : str
        Plain-language description.
    low, high : float
        Range.
    scale : {"lin", "log"}
        Uniform on the value or on its logarithm.
    unit : str
    source : str
        Basis for the range.
    """

    name: str
    label: str
    low: float
    high: float
    scale: Literal["lin", "log"]
    unit: str
    source: str

    def from_unit(self, u: NDArray[np.float64]) -> NDArray[np.float64]:
        """Map u in [0, 1] to the input's range."""
        u = np.asarray(u, float)
        if self.scale == "log":
            return np.exp(np.log(self.low) + u * (np.log(self.high) - np.log(self.low)))
        return self.low + u * (self.high - self.low)

    @property
    def nominal(self) -> float:
        """Midpoint of the range (geometric for "log")."""
        return float(self.from_unit(np.array(0.5)))


PROJECTION_INPUTS: tuple[Input, ...] = (
    Input("fragment_scale", "Breakup-model fragment count multiplier", 0.5, 2.0, "log", "-",
          "Assumed: a factor of two either way on the NASA breakup model's counts of fragments >= 10 cm."),
    Input("ballistic_N", "Ballistic coefficient of fragments, B_N", 0.02, 0.2, "log", "m^2/kg",
          "Assumed: about three times either way around 0.069, the MOCAT-3 value (D'Ambrosio et al. 2022, Table 3 "
          "with C_D = 2.2)."),
    Input("ballistic_D", "Ballistic coefficient of derelicts, B_D", 0.005, 0.04, "log", "m^2/kg",
          "Assumed: about three times either way around 0.017, the MOCAT-3 value (same source)."),
    Input("density_scale", "Mean density relative to the exponential table", 0.5, 2.0, "log", "-",
          "Assumed: long-run mean density over the projection within a factor of two of the table's mean-activity "
          "values."),
    Input("solar_amplitude", "Solar-cycle density amplitude A in 1 + A cos(...)", 0.3, 0.8, "lin", "-",
          "Assumed: a maximum-to-minimum density ratio between about 2 and 9 at a few hundred kilometres."),
    Input("explosion_rate", "Explosion probability per derelict per year", 1e-5, 1e-3, "log", "1/yr",
          "ESA Space Environment Report 2026, p. 4: 9.8 non-deliberate fragmentations per year in all orbits over "
          "the last two decades, 0.4 per year excluding systematic and unexplained events; divided by the few "
          "thousand derelicts in LEO this spans roughly 1e-4 to 2e-3. The range is shifted down for passivation."),
    Input("lifetime", "Operational lifetime of satellites", 5.0, 10.0, "lin", "yr",
          "MOCAT-3 uses 5 yr (D'Ambrosio et al. 2022, Table 2); 10 yr is an assumed upper value."),
    Input("disposal", "Fraction of satellites disposed of at end of life, P_M", 0.85, 0.99, "lin", "-",
          "ESA Space Environment Report 2026, p. 4: 88-99% of payloads below 1000 kg reaching end of mission "
          "in LEO since 2020 are in orbits that meet the 25-year rule."),
    Input("alpha_active", "Fraction of collisions with derelicts or fragments not avoided, alpha", 0.02, 0.5, "log", "-",
          "Assumed: around the MOCAT-3 value 0.2 (D'Ambrosio et al. 2022, Table 2)."),
    Input("alpha_active_pair", "Fraction of collisions between active satellites not avoided, alpha_SS",
          1e-4, 1e-2, "log", "-",
          "Assumed: up to the MOCAT-3 value 0.01 (D'Ambrosio et al. 2022, Table 2)."),
)

#: Used only with the MOCAT-3 outcome rule.
MOCAT3_DELTA = Input("delta", "Disabling-to-lethal ratio, delta (MOCAT-3 rule only)", 2.0, 20.0, "log", "-",
                     "Assumed: around the MOCAT-3 value 10 (D'Ambrosio et al. 2022, Table 2).")


def to_physical(u: NDArray[np.float64], inputs: tuple[Input, ...]) -> NDArray[np.float64]:
    """Map rows of unit-cube points (n, d) to input values (n, d)."""
    u = np.atleast_2d(np.asarray(u, float))
    if u.shape[1] != len(inputs):
        raise ValueError(f"expected {len(inputs)} columns, got {u.shape[1]}")
    return np.column_stack([inp.from_unit(u[:, k]) for k, inp in enumerate(inputs)])
