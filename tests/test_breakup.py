"""Breakup-model fragment counts against hand calculations, and the collision outcome rules.

Hand values use 0.1^-1.71 = 51.2861 and 0.1^-1.6 = 39.8107. Tolerance 1e-5
relative: the hand values are quoted to six significant figures.
"""

from __future__ import annotations

import pytest

from leo_capacity_uq import breakup as bu
from leo_capacity_uq.collisions import D, N, S, breakup_model_reactions, mocat3_reactions


def test_catastrophic_heavy_target():
    # 1000 kg target, 10 kg projectile, 10 km/s: E = 0.5*10*(1e4)^2/1000 = 5.0e5 J/kg (500 J/g) -> catastrophic.
    # N = 0.1 * 1010^0.75 * 51.2861 = 0.1 * 179.159 * 51.2861 = 918.842
    assert bu.specific_impact_energy(1000, 10, 10) == pytest.approx(5.0e5)
    assert bu.is_catastrophic(1000, 10, 10)
    assert bu.collision_fragment_count(1000, 10, 10, True) == pytest.approx(918.842, rel=1e-5)


def test_non_catastrophic_small_projectile():
    # 1000 kg target, 0.5 kg projectile, 10 km/s: E = 0.5*0.5*1e8/1000 = 2.5e4 J/kg (25 J/g) -> not catastrophic.
    # M = 0.5 * 10^2 = 50 kg; N = 0.1 * 50^0.75 * 51.2861 = 0.1 * 18.8030 * 51.2861 = 96.4334
    assert bu.specific_impact_energy(0.5, 1000, 10) == pytest.approx(2.5e4)
    assert not bu.is_catastrophic(1000, 0.5, 10)
    assert bu.collision_fragment_count(1000, 0.5, 10, False) == pytest.approx(96.4334, rel=1e-5)


def test_satellite_hit_by_tracked_fragment():
    # 223 kg satellite, 0.64 kg fragment, 10 km/s: E = 0.5*0.64*1e8/223 = 1.43498e5 J/kg -> catastrophic.
    # N = 0.1 * 223.64^0.75 * 51.2861 = 0.1 * 57.8317 * 51.2861 = 296.594
    assert bu.specific_impact_energy(223, 0.64, 10) == pytest.approx(1.43498e5, rel=1e-5)
    assert bu.is_catastrophic(0.64, 223, 10)
    assert bu.collision_fragment_count(223, 0.64, 10, True) == pytest.approx(296.594, rel=1e-5)


def test_threshold_boundary_is_inclusive():
    # 0.8 kg on 1000 kg at 10 km/s gives exactly 40 J/g; 0.79 kg gives 39.5 J/g.
    assert bu.is_catastrophic(1000, 0.8, 10)
    assert not bu.is_catastrophic(1000, 0.79, 10)


def test_explosion_count():
    # N = 6 * 39.8107 = 238.864 for S = 1; S scales linearly.
    assert bu.explosion_fragment_count() == pytest.approx(238.864, rel=1e-5)
    assert bu.explosion_fragment_count(0.5) == pytest.approx(0.5 * 238.864, rel=1e-5)


def test_one_tonne_reference_value():
    # About 912 fragments >= 10 cm for M = 1000 kg (0.1 * 177.828 * 51.2861).
    assert bu.collision_fragment_count(500, 500, 10, True) == pytest.approx(912.011, rel=1e-5)


def test_invalid_length_rejected():
    with pytest.raises(ValueError):
        bu.collision_fragment_count(1, 1, 10, True, min_length_m=0.0)
    with pytest.raises(ValueError):
        bu.explosion_fragment_count(1.0, min_length_m=-0.1)


def _by_label(reactions):
    return {r.label: r for r in reactions}


def test_breakup_rule_outcomes_for_nominal_masses():
    rx = _by_label(breakup_model_reactions((223, 223, 0.64), 10, 0.01, 0.2))
    assert set(rx) == {
        "S-S catastrophic", "S-D catastrophic", "S-N catastrophic",
        "D-D catastrophic", "D-N catastrophic", "N-N catastrophic",
    }
    assert rx["S-S catastrophic"].change == pytest.approx((-2, 0, 0.1 * 446**0.75 * 0.1**-1.71))
    assert rx["S-N catastrophic"].change == pytest.approx((-1, 0, 296.594 - 1), rel=1e-5)
    assert rx["S-S catastrophic"].multiplier == pytest.approx(0.005)
    assert rx["D-N catastrophic"].multiplier == 1.0


def test_breakup_rule_non_catastrophic_disables_active_target():
    # A 2000 kg satellite hit by a 0.64 kg fragment at 10 km/s: 16 J/g, not catastrophic.
    rx = _by_label(breakup_model_reactions((2000, 2000, 0.64), 10, 0.01, 0.2, fragment_collisions=False))
    assert "N-N catastrophic" not in rx
    sn = rx["S-N non-catastrophic"]
    n = 0.1 * (0.64 * 100) ** 0.75 * 0.1**-1.71  # 116.047
    assert sn.change[S] == -1 and sn.change[D] == 1 and sn.change[N] == pytest.approx(n - 1)
    dn = rx["D-N non-catastrophic"]
    assert dn.change[D] == 0 and dn.change[N] == pytest.approx(n - 1)


def test_breakup_rule_custom_threshold():
    rx = _by_label(breakup_model_reactions((223, 223, 0.64), 10, 0.01, 0.2, threshold_j_per_kg=1e6))
    assert "S-N non-catastrophic" in rx


def test_mocat3_rule_matches_published_equations():
    # D'Ambrosio et al. (2022), Eqs. 16-18, with delta = 10, alpha = 0.2, alpha_a = 0.01.
    rx = _by_label(mocat3_reactions((223, 223, 0.64), 10, 0.01, 0.2, 10.0))
    assert rx["S-S"].multiplier == 0.01 and rx["S-S"].change[S] == -1
    assert rx["S-N disabling"].multiplier == 10.0 and rx["S-N disabling"].change == (-1, 1, 0)
    assert rx["S-N lethal"].change[N] == pytest.approx(116.047, rel=1e-5)  # non-catastrophic, M = 0.64*10^2
    assert rx["D-D"].change == pytest.approx((0, -1, 0.1 * 446**0.75 * 0.1**-1.71))
    assert rx["N-N"].change[N] == pytest.approx(116.047, rel=1e-5)


def test_fragment_scale_multiplies_counts():
    # At the nominal masses every channel is catastrophic, so the change in N is
    # (fragments created) - (fragments destroyed), and only the first part scales.
    one = breakup_model_reactions((223, 223, 0.64), 10, 0.01, 0.2)
    two = breakup_model_reactions((223, 223, 0.64), 10, 0.01, 0.2, fragment_scale=2.0)
    for a, b in zip(one, two):
        destroyed = (a.i == N) + (a.j == N)
        assert b.change[N] + destroyed == pytest.approx(2 * (a.change[N] + destroyed))
    m1 = mocat3_reactions((223, 223, 0.64), 10, 0.01, 0.2, 10.0)
    m2 = mocat3_reactions((223, 223, 0.64), 10, 0.01, 0.2, 10.0, fragment_scale=0.5)
    for a, b in zip(m1, m2):
        assert b.change[N] == pytest.approx(0.5 * a.change[N])
