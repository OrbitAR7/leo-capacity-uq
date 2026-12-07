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

__all__ = ["Input", "PROJECTION_INPUTS", "MOCAT3_DELTA", "EXPLOSION_RATE_WIDE", "to_physical"]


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
    Input("explosion_rate", "Explosion probability per derelict per year", 2e-4, 6e-4, "log", "1/yr",
          "Derived from the catalogue: GCAT lists 205 catalogued fragments a year in 2006-2025 (186 in 2006-2015, "
          "224 in 2016-2025) from LEO breakups other than weapons tests and collisions. Each modelled explosion "
          "gives 238.9 fragments >= 10 cm, and the grid holds 2,736 derelicts at the end of 2025 (2,373 on average over "
          "2006-2025 in the hindcast at mid-range inputs), so the rate is F / (238.9 D) = 3.1e-4 to 3.6e-4. Widened to 2e-4 to 6e-4 for fragments "
          "never catalogued (upward) and for more passivation (downward). The catalogue constrains the product of "
          "this rate and the fragments per explosion."),
    Input("lifetime", "Operational lifetime of satellites", 5.0, 10.0, "lin", "yr",
          "MOCAT-3 uses 5 yr (D'Ambrosio et al. 2022, Table 2); 10 yr is an assumed upper value."),
    Input("disposal_constellation", "Fraction of large-constellation satellites removed by a manoeuvre at end of "
          "life, P_M,con", 0.85, 0.99, "lin", "-",
          "McDowell's constellation statistics (planet4589.org/space/con, data of 6 Dec 2026): of the Starlink "
          "satellites that reached their operating shell and later ended operations, 1,941 were lowered or are being "
          "lowered for disposal and 169 failed and decayed without control (0.92); counting the 182 that failed "
          "before reaching their shell as failures as well gives 0.85. OneWeb: 8 of 11 (a small sample at 1,200 km). "
          "Qianfan: 22 satellites failed in orbit, none disposed of yet. ESA Space Environment Report 2026, Fig. 6.6: "
          "about 1% of constellation payloads that reached end of life since 2020 were left in non-compliant orbits. "
          "Lower end 0.85 (the record above, Starlink dominating the launch stream); upper end 0.99."),
    Input("disposal_other", "Fraction of other satellites removed by a manoeuvre at end of life, P_M,other",
          0.5, 0.99, "lin", "-",
          "ESA Space Environment Report 2026, p. 6: over the last decade 5-50% of payloads ending their mission in "
          "LEO orbits that do not decay within 25 years disposed of themselves successfully, and only 54% of "
          "payloads above 1000 kg are set to leave orbit within 25 years; 90% is the common target, and near 100% "
          "is what the report says will be needed. Lower end 0.5, upper end 0.99. The report's 88-99% for payloads "
          "below 1000 kg is natural compliance (orbits low enough to decay), which this model represents by drag "
          "on the derelicts, not by P_M."),
    Input("alpha_active", "Fraction of collisions with derelicts or fragments not avoided, alpha", 0.02, 0.5, "log", "-",
          "Assumed: around the MOCAT-3 value 0.2 (D'Ambrosio et al. 2022, Table 2)."),
    Input("alpha_active_pair", "Fraction of collisions between active satellites not avoided, alpha_SS",
          1e-4, 1e-2, "log", "-",
          "Assumed: up to the MOCAT-3 value 0.01 (D'Ambrosio et al. 2022, Table 2)."),
)

#: Used only with the MOCAT-3 outcome rule.
MOCAT3_DELTA = Input("delta", "Disabling-to-lethal ratio, delta (MOCAT-3 rule only)", 2.0, 20.0, "log", "-",
                     "Assumed: around the MOCAT-3 value 10 (D'Ambrosio et al. 2022, Table 2).")


#: Sensitivity case only: the two-decade explosion range used before the rate was
#: derived from the catalogue. It shows how much the ranking depends on that range.
EXPLOSION_RATE_WIDE = Input(
    "explosion_rate", "Explosion probability per derelict per year (wide sensitivity case)", 1e-5, 1e-3, "log", "1/yr",
    "Sensitivity case: ESA Space Environment Report 2026, p. 5, 9.8 non-deliberate fragmentations a year in all "
    "orbits, most of them small, divided by the few thousand derelicts in LEO, then shifted down for passivation.")


def to_physical(u: NDArray[np.float64], inputs: tuple[Input, ...]) -> NDArray[np.float64]:
    """Map rows of unit-cube points (n, d) to input values (n, d)."""
    u = np.atleast_2d(np.asarray(u, float))
    if u.shape[1] != len(inputs):
        raise ValueError(f"expected {len(inputs)} columns, got {u.shape[1]}")
    return np.column_stack([inp.from_unit(u[:, k]) for k, inp in enumerate(inputs)])
