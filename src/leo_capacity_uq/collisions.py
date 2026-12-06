"""Collision rate coefficients and collision outcome rules.

Units: radius in m, relative speed in km/s, volume in km^3, rate coefficient
in yr^-1 (per pair of objects).

A collision rule is a list of :class:`Reaction` objects. Each reaction
involves an ordered species pair (i, j), occurs at rate

    multiplier * phi_ij * x_i * x_j          [collisions per year per shell]

and changes the species counts (S, D, N) by ``change`` per event. The
multiplier carries the collision-avoidance failure fraction and, for i == j,
the factor 1/2 that counts each unordered pair once.

Two rules are provided:

- :func:`breakup_model_reactions`: outcomes from the NASA breakup model with
  the 40 J/g catastrophic threshold (this repository's default);
- :func:`mocat3_reactions`: the outcome matrix of the MOCAT-3 source-sink model
  as published by D'Ambrosio, Lifson and Linares (2022), Eqs. 8-11 and 16-18,
  used only to compare against their results.
"""

from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from numpy.typing import ArrayLike, NDArray

from .breakup import collision_fragment_count, is_catastrophic
from .constants import KM_PER_M, SECONDS_PER_YEAR

__all__ = [
    "S",
    "D",
    "N",
    "SPECIES",
    "Reaction",
    "collision_rate_coefficient",
    "breakup_model_reactions",
    "mocat3_reactions",
]

#: Species indices: active satellites, derelict intact objects, tracked fragments.
S, D, N = 0, 1, 2
SPECIES = ("S", "D", "N")


@dataclass(frozen=True)
class Reaction:
    """One collision channel between species ``i`` and ``j`` (i <= j).

    Attributes
    ----------
    i, j : int
        Species indices.
    multiplier : float
        Dimensionless factor applied to phi_ij x_i x_j.
    change : tuple of float
        Change in (S, D, N) per collision, including fragments created.
    label : str
        Short description.
    """

    i: int
    j: int
    multiplier: float
    change: tuple[float, float, float]
    label: str = ""


def collision_rate_coefficient(
    radius_i_m: ArrayLike, radius_j_m: ArrayLike, v_rel_km_s: float, volume_km3: ArrayLike
) -> NDArray[np.float64]:
    """Kinetic-gas collision rate coefficient phi_ij [yr^-1].

    phi_ij = pi (r_i + r_j)^2 v_rel / V, with the radii converted to km and
    v_rel to km/yr, so that phi_ij x_i x_j is collisions per year in a shell
    of volume V holding x_i and x_j objects (Kessler and Cour-Palais 1978;
    D'Ambrosio et al. 2022, Eqs. 6-7).
    """
    r = (np.asarray(radius_i_m, float) + np.asarray(radius_j_m, float)) * KM_PER_M
    v = v_rel_km_s * SECONDS_PER_YEAR
    return np.pi * r * r * v / np.asarray(volume_km3, float)


def _avoidance(i: int, j: int, alpha_active_pair: float, alpha_active: float) -> float:
    if i == S and j == S:
        return alpha_active_pair
    if S in (i, j):
        return alpha_active
    return 1.0


def breakup_model_reactions(
    mass_kg: ArrayLike,
    v_rel_km_s: float,
    alpha_active_pair: float,
    alpha_active: float,
    min_length_m: float = 0.1,
    fragment_collisions: bool = True,
    threshold_j_per_kg: float | None = None,
    fragment_scale: float = 1.0,
) -> list[Reaction]:
    """Collision outcomes from the NASA breakup model.

    For each species pair the heavier object is the target. If the projectile's
    kinetic energy per unit target mass is at least the threshold (40 J/g), both
    objects are destroyed and 0.1 (m_t + m_p)^0.75 Lc^-1.71 fragments are
    created. Otherwise the projectile is destroyed, 0.1 (m_p v^2)^0.75 Lc^-1.71
    fragments are created, and the target survives; an active target is
    disabled and becomes derelict. Pairs that include an active satellite are
    scaled by the avoidance failure fraction (``alpha_active_pair`` for two
    active satellites, ``alpha_active`` otherwise).

    Parameters
    ----------
    mass_kg : array_like, shape (3,)
        Mean mass of S, D and N objects [kg].
    v_rel_km_s : float
        Mean relative speed [km/s].
    alpha_active_pair, alpha_active : float
        Fraction of collisions not avoided, for S-S pairs and for S with D or N.
    min_length_m : float
        Smallest fragment counted [m]; 0.1 m matches the catalogue threshold.
    fragment_collisions : bool
        Include N-N collisions.
    threshold_j_per_kg : float, optional
        Catastrophic threshold; default 40 J/g.
    fragment_scale : float
        Multiplier on every breakup-model fragment count (an uncertainty
        factor on the model). Default 1.
    """
    m = np.asarray(mass_kg, dtype=float)
    kwargs = {} if threshold_j_per_kg is None else {"threshold_j_per_kg": threshold_j_per_kg}
    out = []
    for i in range(3):
        for j in range(i, 3):
            if i == N and j == N and not fragment_collisions:
                continue
            target, proj = (i, j) if m[i] >= m[j] else (j, i)
            cat = is_catastrophic(m[i], m[j], v_rel_km_s, **kwargs)
            n_frag = fragment_scale * collision_fragment_count(m[i], m[j], v_rel_km_s, cat, min_length_m)
            change = np.zeros(3)
            if cat:
                change[i] -= 1.0
                change[j] -= 1.0
            else:
                change[proj] -= 1.0
                if target == S:
                    change[S] -= 1.0
                    change[D] += 1.0
            change[N] += n_frag
            mult = _avoidance(i, j, alpha_active_pair, alpha_active) * (0.5 if i == j else 1.0)
            kind = "catastrophic" if cat else "non-catastrophic"
            out.append(Reaction(i, j, mult, tuple(change), f"{SPECIES[i]}-{SPECIES[j]} {kind}"))
    return out


def mocat3_reactions(
    mass_kg: ArrayLike,
    v_rel_km_s: float,
    alpha_active_pair: float,
    alpha_active: float,
    delta: float,
    min_length_m: float = 0.1,
    fragment_scale: float = 1.0,
) -> list[Reaction]:
    """Collision outcomes of MOCAT-3 as published (D'Ambrosio et al. 2022).

    Transcribed from Eqs. 16-18 of the paper. Intact-intact pairs use the
    catastrophic count (Eq. 10) and pairs involving fragments the
    non-catastrophic count with the lighter mass as projectile (Eq. 11).
    ``delta`` is the ratio of disabling to lethal debris; collisions with an
    active satellite disable it (to D) at delta times the lethal rate. The
    equations are reproduced as written, including that an S-D collision does
    not remove the derelict, that fragment collisions do not remove the
    colliding fragments, and that no factor 1/2 is applied to like pairs.
    ``fragment_scale`` multiplies every fragment count (default 1).
    """
    m = np.asarray(mass_kg, dtype=float)

    def nf(i: int, j: int, cat: bool) -> float:
        return fragment_scale * collision_fragment_count(m[i], m[j], v_rel_km_s, cat, min_length_m)

    a, aa = alpha_active, alpha_active_pair
    return [
        Reaction(S, S, aa, (-1.0, 0.0, nf(S, S, True)), "S-S"),
        Reaction(S, D, a, (-1.0, 0.0, nf(S, D, True)), "S-D lethal"),
        Reaction(S, D, delta, (-1.0, 1.0, 0.0), "S-D disabling"),
        Reaction(S, N, a, (-1.0, 0.0, nf(S, N, False)), "S-N lethal"),
        Reaction(S, N, delta, (-1.0, 1.0, 0.0), "S-N disabling"),
        Reaction(D, D, 1.0, (0.0, -1.0, nf(D, D, True)), "D-D"),
        Reaction(D, N, 1.0, (0.0, -1.0, nf(D, N, False)), "D-N"),
        Reaction(N, N, 1.0, (0.0, 0.0, nf(N, N, False)), "N-N"),
    ]
