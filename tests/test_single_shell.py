"""Single-shell model: analytic solutions, conservation, rates and the Jacobian.

Tolerances
----------
- 1e-8 relative for integrated solutions: the integrator runs at rtol 1e-12,
  so this leaves four orders of margin.
- 1e-12 relative for root solves and for conservation identities: these hold
  to floating-point rounding of sums of a few terms.
- 1e-6 relative for the Jacobian against central differences: the error of a
  central difference with step ~1e-5 relative is of that order.
"""

from __future__ import annotations

import math

import numpy as np
import pytest

from leo_capacity_uq import model as m
from leo_capacity_uq.collisions import D, N, S, collision_rate_coefficient
from leo_capacity_uq.shells import ShellGrid

SHELL = ShellGrid([500.0, 550.0])
SPECIES = m.Species(
    mass_kg=(223.0, 223.0, 0.64),
    radius_m=(0.745, 0.745, 0.09),
    ballistic_m2_kg=(0.0172, 0.0172, 0.0688),
)
TIGHT = dict(rtol=1e-12, atol=1e-12)


def params(**kw) -> m.ModelParameters:
    base = dict(shells=SHELL, species=SPECIES, collision_rule="none", disposal_fraction=0.9)
    base.update(kw)
    return m.ModelParameters(**base)


def hand_drag_rate(h_lo, h_hi, B):
    """d = rho B sqrt(mu a) / width, from the table row at 500 km, in 1/yr."""
    h = 0.5 * (h_lo + h_hi)
    rho = 6.967e-13 * math.exp(-(h - 500.0) / 63.822)
    a = (6378.137 + h) * 1000.0
    dadt = rho * B * math.sqrt(3.986004418e14 * a)  # m/s
    return dadt * 365.25 * 86400.0 / 1000.0 / (h_hi - h_lo)


def test_drag_rate_matches_hand_calculation():
    mod = m.SourceSinkModel(params())
    d = mod.drag_rates(0.0)
    assert d[S, 0] == 0.0  # active satellites hold their orbit
    assert d[D, 0] == pytest.approx(hand_drag_rate(500, 550, 0.0172), rel=1e-12)
    assert d[N, 0] == pytest.approx(hand_drag_rate(500, 550, 0.0688), rel=1e-12)


def test_pure_decay_is_exponential():
    mod = m.SourceSinkModel(params())
    tau = 1.0 / mod.drag_rates(0.0)[N, 0]
    x0 = np.array([[0.0], [0.0], [1000.0]])
    t = np.linspace(0, 5 * tau, 11)
    tr = m.simulate(mod, x0, (0, t[-1]), t, method="DOP853", **TIGHT)
    np.testing.assert_allclose(tr.x[:, N, 0], 1000.0 * np.exp(-t / tau), rtol=1e-8)


def test_two_species_steady_state():
    lam_s, lam_d = 120.0, 15.0
    mod = m.SourceSinkModel(params(launch_S=lam_s, launch_D=lam_d, lifetime_yr=6.0))
    dD = mod.drag_rates(0.0)[D, 0]
    s_star = lam_s * 6.0
    d_star = ((1 - 0.9) * lam_s + lam_d) / dD
    x = m.equilibrium(mod, [[1.0], [1.0], [0.0]])
    assert x[S, 0] == pytest.approx(s_star, rel=1e-12)
    assert x[D, 0] == pytest.approx(d_star, rel=1e-12)
    assert x[N, 0] == pytest.approx(0.0, abs=1e-12)
    T = 30 * max(6.0, 1.0 / dD)
    tr = m.simulate(mod, np.zeros((3, 1)), (0, T), [T], method="Radau", **TIGHT)
    assert tr.x[-1, S, 0] == pytest.approx(s_star, rel=1e-8)
    assert tr.x[-1, D, 0] == pytest.approx(d_star, rel=1e-8)


def test_explosion_steady_state():
    eps = 1e-3
    mod = m.SourceSinkModel(params(launch_D=10.0, explosion_rate_per_yr=eps))
    dD, dN = mod.drag_rates(0.0)[D, 0], mod.drag_rates(0.0)[N, 0]
    d_star = 10.0 / (dD + eps)
    n_star = 6.0 * 0.1**-1.6 * eps * d_star / dN
    x = m.equilibrium(mod, [[0.0], [1.0], [1.0]])
    assert x[D, 0] == pytest.approx(d_star, rel=1e-12)
    assert x[N, 0] == pytest.approx(n_star, rel=1e-12)


def test_count_conserved_without_drag_collisions_or_launches():
    mod = m.SourceSinkModel(params(drag=False))
    x0 = np.array([[500.0], [200.0], [3000.0]])
    tr = m.simulate(mod, x0, (0, 20), np.linspace(0, 20, 9), method="DOP853", tally=True, **TIGHT)
    disposed = tr.tally[:, m.TALLY_NAMES.index("disposed")]
    total = tr.x.sum(axis=(1, 2)) + disposed
    np.testing.assert_allclose(total, x0.sum(), rtol=1e-12)
    assert disposed[-1] > 0.0  # the tally is actually exercised


def test_accounting_identity_with_every_process():
    mod = m.SourceSinkModel(params(
        launch_S=300.0, launch_D=20.0, explosion_rate_per_yr=1e-3, collision_rule="breakup_model",
        external=lambda t: np.array([[0.0], [0.0], [50.0 if 2 <= t < 3 else 0.0]]),
    ))
    x0 = np.array([[2000.0], [800.0], [5000.0]])
    tr = m.simulate(mod, x0, (0, 10), np.linspace(0, 10, 21), method="DOP853", tally=True,
                    rtol=1e-12, atol=1e-9, max_step=0.05)
    tal = dict(zip(m.TALLY_NAMES, tr.tally.T))
    lhs = tr.x.sum(axis=(1, 2)) - x0.sum()
    rhs = (tal["launched"] + tal["external"] + tal["top_inflow"] - tal["disposed"]
           - tal["decayed"] + tal["fragmentation_net"])
    np.testing.assert_allclose(lhs, rhs, rtol=0, atol=1e-12 * tr.x.sum(axis=(1, 2)).max())
    assert tal["fragmentation_net"][-1] > 0 and tal["decayed"][-1] > 0 and tal["external"][-1] > 0


def test_collision_rate_coefficient_by_hand():
    # pi (1.0 m + 0.5 m)^2 * 10 km/s / V for the 500-550 km shell.
    V = 4 / 3 * math.pi * ((6378.137 + 550) ** 3 - (6378.137 + 500) ** 3)
    expected = math.pi * (1.5e-3) ** 2 * 10.0 * 365.25 * 86400.0 / V
    assert SHELL.volumes_km3[0] == pytest.approx(V, rel=1e-14)
    assert collision_rate_coefficient(1.0, 0.5, 10.0, V) == pytest.approx(expected, rel=1e-14)


def test_collision_rate_coefficient_properties():
    phi = collision_rate_coefficient(0.7, 0.2, 10.0, 1e10)
    assert collision_rate_coefficient(0.2, 0.7, 10.0, 1e10) == phi
    assert collision_rate_coefficient(0.7, 0.2, 10.0, 2e10) == pytest.approx(phi / 2, rel=1e-15)
    assert collision_rate_coefficient(0.7, 0.2, 20.0, 1e10) == pytest.approx(2 * phi, rel=1e-15)
    assert collision_rate_coefficient(0.0, 0.0, 10.0, 1e10) == 0.0


def test_collision_rate_uses_avoidance_and_half_for_like_pairs():
    mod = m.SourceSinkModel(params(collision_rule="breakup_model", alpha_active_pair=0.01,
                                   alpha_active=0.2))
    V = SHELL.volumes_km3[0]
    r = SPECIES.radius_m
    labels = {rx.label.split()[0]: k for k, rx in enumerate(mod.reactions)}
    kap = mod.collision_rate_coefficients()[:, 0]
    assert kap[labels["S-S"]] == pytest.approx(0.01 * 0.5 * collision_rate_coefficient(r[0], r[0], 10, V))
    assert kap[labels["S-N"]] == pytest.approx(0.2 * collision_rate_coefficient(r[0], r[2], 10, V))
    assert kap[labels["D-N"]] == pytest.approx(collision_rate_coefficient(r[1], r[2], 10, V))
    assert kap[labels["N-N"]] == pytest.approx(0.5 * collision_rate_coefficient(r[2], r[2], 10, V))


def central_difference_jacobian(fun, y, rel=1e-5):
    J = np.zeros((y.size, y.size))
    for k in range(y.size):
        h = rel * max(abs(y[k]), 1.0)
        yp, ym = y.copy(), y.copy()
        yp[k] += h
        ym[k] -= h
        J[:, k] = (fun(yp) - fun(ym)) / (2 * h)
    return J


@pytest.mark.parametrize("rule", ["breakup_model", "mocat3"])
def test_jacobian_matches_finite_differences(rule):
    mod = m.SourceSinkModel(params(launch_S=100.0, explosion_rate_per_yr=2e-3, collision_rule=rule))
    y = np.array([4000.0, 1500.0, 9000.0])
    J = mod.jacobian(0.0, y)
    Jfd = central_difference_jacobian(lambda v: mod.rhs(0.0, v), y)
    np.testing.assert_allclose(J, Jfd, rtol=1e-6, atol=1e-9 * np.abs(J).max())
    G = mod.tally_gradient(0.0, y)
    Gfd = np.column_stack([
        (mod.tally_rates(0.0, y + e) - mod.tally_rates(0.0, y - e)) / (2 * e.sum())
        for e in np.diag(1e-5 * np.maximum(np.abs(y), 1.0))
    ])
    np.testing.assert_allclose(G, Gfd, rtol=1e-6, atol=1e-9 * np.abs(G).max())


def test_solver_failure_raises(monkeypatch):
    class Failed:
        success = False
        message = "forced failure"

    monkeypatch.setattr(m, "solve_ivp", lambda *a, **k: Failed())
    mod = m.SourceSinkModel(params())
    with pytest.raises(m.SimulationError, match="forced failure"):
        m.simulate(mod, np.ones(3), (0, 1))


def test_equilibrium_failure_raises():
    # Launches with no sink for D: no equilibrium exists.
    mod = m.SourceSinkModel(params(launch_D=10.0, drag=False))
    with pytest.raises(m.SimulationError):
        m.equilibrium(mod, [[0.0], [1.0], [0.0]])


def test_invalid_inputs_rejected():
    with pytest.raises(ValueError):
        m.SourceSinkModel(params(lifetime_yr=0.0))
    with pytest.raises(ValueError):
        m.SourceSinkModel(params(disposal_fraction=1.5))
    with pytest.raises(ValueError):
        m.SourceSinkModel(params(disposal_fraction=[0.5, 0.9]))
    with pytest.raises(ValueError):
        m.SourceSinkModel(params(launch_S=[1.0, 2.0]))
    with pytest.raises(ValueError):
        m.SourceSinkModel(params(collision_rule="other"))
    mod = m.SourceSinkModel(params())
    with pytest.raises(ValueError):
        m.simulate(mod, np.ones(4), (0, 1))


def test_time_varying_disposal_matches_constant_at_each_time():
    varying = m.SourceSinkModel(params(disposal_fraction=lambda t: 0.5 if t < 10 else 0.9, launch_S=10.0))
    early = m.SourceSinkModel(params(disposal_fraction=0.5, launch_S=10.0))
    late = m.SourceSinkModel(params(disposal_fraction=0.9, launch_S=10.0))
    y = np.array([100.0, 50.0, 20.0])
    np.testing.assert_array_equal(varying.rhs(5.0, y), early.rhs(5.0, y))
    np.testing.assert_array_equal(varying.rhs(15.0, y), late.rhs(15.0, y))
    np.testing.assert_array_equal(varying.jacobian(15.0, y), late.jacobian(15.0, y))
    np.testing.assert_array_equal(varying.tally_rates(5.0, y), early.tally_rates(5.0, y))
