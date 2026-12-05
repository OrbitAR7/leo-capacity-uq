"""Fragment counts from the NASA standard breakup model.

Units: mass in kg, relative speed in km/s, characteristic length in m,
specific energy in J/kg.

Formulas (Krisko, "Proper implementation of the 1998 NASA breakup model",
Orbital Debris Quarterly News 15(4), 2011, pp. 4-5, Eqs. 1-4, summarising
Johnson et al., Adv. Space Res. 28(9), 2001, 1377-1384):

- explosions: N(Lc) = 6 S Lc^-1.6                              (Eq. 1)
- collisions: N(Lc) = 0.1 M^0.75 Lc^-1.71                       (Eq. 2)
  with M = m_t + m_p for a catastrophic collision               (Eq. 3)
  and  M = m_p v^2 (v in km/s) otherwise                        (Eq. 4)

N(Lc) is the number of fragments with characteristic length >= Lc.

A collision is catastrophic when the projectile's kinetic energy divided by
the target mass is at least 40 J/g (Johnson et al. 2001; the value is taken
from secondary sources citing that paper and has not been read in the
original). The target is the more massive object.
"""

from __future__ import annotations

__all__ = [
    "CATASTROPHIC_THRESHOLD_J_PER_KG",
    "collision_fragment_count",
    "explosion_fragment_count",
    "is_catastrophic",
    "specific_impact_energy",
]

#: Catastrophic-collision threshold, 40 J/g [J/kg] (Johnson et al. 2001).
CATASTROPHIC_THRESHOLD_J_PER_KG = 40.0e3


def specific_impact_energy(mass_a_kg: float, mass_b_kg: float, v_rel_km_s: float) -> float:
    """Projectile kinetic energy per unit target mass [J/kg].

    The target is the heavier of the two objects; for equal masses either one.
    E = 0.5 m_p v^2 / m_t with v converted to m/s.
    """
    m_t, m_p = max(mass_a_kg, mass_b_kg), min(mass_a_kg, mass_b_kg)
    v = v_rel_km_s * 1.0e3
    return 0.5 * m_p * v * v / m_t


def is_catastrophic(
    mass_a_kg: float,
    mass_b_kg: float,
    v_rel_km_s: float,
    threshold_j_per_kg: float = CATASTROPHIC_THRESHOLD_J_PER_KG,
) -> bool:
    """True when the specific impact energy is at least the threshold (40 J/g by default)."""
    return specific_impact_energy(mass_a_kg, mass_b_kg, v_rel_km_s) >= threshold_j_per_kg


def collision_fragment_count(
    mass_a_kg: float,
    mass_b_kg: float,
    v_rel_km_s: float,
    catastrophic: bool,
    min_length_m: float = 0.1,
) -> float:
    """Number of collision fragments with characteristic length >= ``min_length_m``.

    N = 0.1 M^0.75 Lc^-1.71 with M = m_t + m_p (catastrophic) or
    M = m_p v^2, v in km/s (non-catastrophic); Krisko 2011, Eqs. 2-4.
    The count is an expected value and is not rounded.
    """
    if min_length_m <= 0:
        raise ValueError("min_length_m must be positive")
    m_p = min(mass_a_kg, mass_b_kg)
    m = (mass_a_kg + mass_b_kg) if catastrophic else m_p * v_rel_km_s**2
    return 0.1 * m**0.75 * min_length_m**-1.71


def explosion_fragment_count(scale: float = 1.0, min_length_m: float = 0.1) -> float:
    """Number of explosion fragments with characteristic length >= ``min_length_m``.

    N = 6 S Lc^-1.6 (Krisko 2011, Eq. 1), with S the empirical scaling factor
    (between 0.1 and 1 depending on the exploding body type).
    """
    if min_length_m <= 0:
        raise ValueError("min_length_m must be positive")
    return 6.0 * scale * min_length_m**-1.6
