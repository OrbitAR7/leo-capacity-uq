"""36-shell model: drag flux between shells, the accounting identity, the Jacobian, equilibria.

Tolerances as in test_single_shell.py: 1e-12 relative for identities that
hold to rounding, 1e-6 for central-difference Jacobians.
"""

from __future__ import annotations

import numpy as np
import pytest

from leo_capacity_uq import model as m
from leo_capacity_uq.collisions import D, N, S
from leo_capacity_uq.shells import ShellGrid

GRID = ShellGrid.uniform(200.0, 2000.0, 36)
SPECIES = m.Species(mass_kg=(223.0, 223.0, 0.64), radius_m=(0.745, 0.745, 0.09),
                    ballistic_m2_kg=(0.0172, 0.0172, 0.0688))
RNG = np.random.default_rng(20261204)


def params(**kw) -> m.ModelParameters:
    base = dict(shells=GRID, species=SPECIES)
    base.update(kw)
    return m.ModelParameters(**base)


def launches():
    lam = np.zeros(36)
    lam[6:12] = 200.0  # 500-800 km
    return lam


def identity_residual(mod, y, t=0.0):
    """sum(rhs) minus the signed sum of the tally rates; zero for every state."""
    r = mod.tally_rates(t, y)
    signed = r[0] + r[1] + r[2] - r[3] - r[4] + r[5]
    return mod.rhs(t, y).sum() - signed, np.abs(mod.rhs(t, y)).sum()


@pytest.mark.parametrize("mirror", [False, True])
@pytest.mark.parametrize("rule", ["breakup_model", "mocat3", "none"])
def test_total_changes_only_through_sources_lowest_shell_and_fragmentation(rule, mirror):
    mod = m.SourceSinkModel(params(launch_S=launches(), launch_D=5.0, explosion_rate_per_yr=1e-3,
                                   collision_rule=rule, top_shell_mirror=mirror,
                                   external=lambda t: np.full((3, 36), 0.5)))
    for _ in range(5):
        y = RNG.uniform(0, 5e4, size=3 * 36)
        res, scale = identity_residual(mod, y)
        assert abs(res) <= 1e-12 * scale


def test_drag_moves_objects_down_one_shell_and_exits_only_at_the_bottom():
    mod = m.SourceSinkModel(params(collision_rule="none"))
    d = mod.drag_rates(0.0)
    for k in (0, 17, 35):
        x = np.zeros((3, 36))
        x[N, k] = 100.0
        f = mod.rhs(0.0, x.ravel()).reshape(3, 36)
        assert f[N, k] == pytest.approx(-100.0 * d[N, k], rel=1e-14)
        if k > 0:
            assert f[N, k - 1] == pytest.approx(100.0 * d[N, k], rel=1e-14)
            assert mod.tally_rates(0.0, x.ravel())[4] == 0.0
        else:
            assert mod.tally_rates(0.0, x.ravel())[4] == pytest.approx(100.0 * d[N, 0], rel=1e-14)
        assert np.count_nonzero(f) == (2 if k > 0 else 1)


def test_drag_rate_falls_with_altitude():
    d = m.SourceSinkModel(params()).drag_rates(0.0)
    assert np.all(np.diff(d[N]) < 0) and np.all(d[S] == 0)
    assert d[N, 0] / d[D, 0] == pytest.approx(0.0688 / 0.0172)


def test_drag_only_run_conserves_count_with_decay_tally():
    mod = m.SourceSinkModel(params(collision_rule="none", disposal_fraction=0.0))
    x0 = np.zeros((3, 36))
    x0[D] = 100.0
    x0[N] = 1000.0
    tr = m.simulate(mod, x0, (0.0, 2.0), np.linspace(0, 2, 5), method="DOP853", tally=True,
                    rtol=1e-12, atol=1e-9)
    total = tr.x.sum(axis=(1, 2)) + tr.tally[:, m.TALLY_NAMES.index("decayed")]
    np.testing.assert_allclose(total, x0.sum(), rtol=1e-12)
    assert tr.x[-1, N, 0] < x0[N, 0]


def test_integrated_identity_with_every_process():
    mod = m.SourceSinkModel(params(launch_S=launches(), launch_D=2.0, explosion_rate_per_yr=1e-3))
    x0 = np.zeros((3, 36))
    x0[S, 6:12], x0[D], x0[N] = 1000.0, 50.0, 300.0
    tr = m.simulate(mod, x0, (0.0, 1.0), [0.0, 0.5, 1.0], method="DOP853", tally=True,
                    rtol=1e-12, atol=1e-9)
    t = tr.tally
    lhs = tr.x.sum(axis=(1, 2)) - x0.sum()
    rhs = t[:, 0] + t[:, 1] + t[:, 2] - t[:, 3] - t[:, 4] + t[:, 5]
    np.testing.assert_allclose(lhs, rhs, rtol=0, atol=1e-12 * tr.x.sum(axis=(1, 2)).max())


def test_density_factor_scales_drag():
    base = m.SourceSinkModel(params())
    hot = m.SourceSinkModel(params(density_factor=lambda t: 1.0 + 0.5 * np.sin(t)))
    np.testing.assert_allclose(hot.drag_rates(np.pi / 2), 1.5 * base.drag_rates(0.0), rtol=1e-15)


def test_time_dependent_launches_and_external_shape_check():
    mod = m.SourceSinkModel(params(launch_S=lambda t: np.full(36, t), collision_rule="none"))
    assert mod.launches(3.0)[S].sum() == pytest.approx(108.0)
    bad = m.SourceSinkModel(params(external=lambda t: np.zeros((3, 5))))
    with pytest.raises(ValueError):
        bad.rhs(0.0, np.zeros(108))


@pytest.mark.parametrize("mirror", [False, True])
def test_jacobian_matches_finite_differences(mirror):
    mod = m.SourceSinkModel(params(launch_S=launches(), explosion_rate_per_yr=1e-3,
                                   top_shell_mirror=mirror, density_factor=lambda t: 1.3))
    y = RNG.uniform(10, 2e4, size=108)
    J = mod.jacobian(0.0, y)
    Jfd = np.zeros_like(J)
    for k in range(108):
        h = 1e-5 * y[k]
        e = np.zeros(108)
        e[k] = h
        Jfd[:, k] = (mod.rhs(0.0, y + e) - mod.rhs(0.0, y - e)) / (2 * h)
    np.testing.assert_allclose(J, Jfd, rtol=1e-6, atol=1e-9 * np.abs(J).max())
    G = mod.tally_gradient(0.0, y)
    Gfd = np.column_stack([
        (mod.tally_rates(0.0, y + e) - mod.tally_rates(0.0, y - e)) / (2 * e.sum())
        for e in np.diag(1e-5 * y)
    ])
    np.testing.assert_allclose(G, Gfd, rtol=1e-6, atol=1e-9 * np.abs(G).max())


def test_long_run_reaches_the_newton_equilibrium_which_is_stable():
    # Rocket bodies only below 500 km. With one per year in every shell up to
    # 2000 km, derelicts accumulate where drag is negligible and the fragment
    # population runs away within a few centuries, so no equilibrium exists.
    lam_d = np.zeros(36)
    lam_d[:6] = 1.0
    mod = m.SourceSinkModel(params(launch_S=launches(), launch_D=lam_d))
    tr = m.simulate(mod, np.zeros((3, 36)), (0.0, 3000.0), [3000.0], rtol=1e-10, atol=1e-8)
    x_eq = m.equilibrium(mod, tr.x[-1])
    np.testing.assert_allclose(tr.x[-1], x_eq, rtol=1e-6, atol=1e-6)
    ev = m.stability_eigenvalues(mod, x_eq)
    assert ev[0].real < 0
    # Satellites sit where they are launched, at lambda * tau_op less collision losses.
    assert x_eq[S, 6:12] == pytest.approx(1000.0, rel=0.01)
    assert np.all(x_eq[S, :6] == pytest.approx(0.0, abs=1e-9))


def test_top_inflow_comes_from_a_virtual_shell_one_width_higher():
    one = m.SourceSinkModel(params(shells=ShellGrid([500.0, 550.0]), top_shell_mirror=True))
    above = m.SourceSinkModel(params(shells=ShellGrid([550.0, 600.0])))
    np.testing.assert_allclose(one.top_inflow_rates(0.0), above.drag_rates(0.0)[:, 0], rtol=1e-14)
    assert np.all(m.SourceSinkModel(params()).top_inflow_rates(0.0) == 0.0)
    hot = m.SourceSinkModel(params(top_shell_mirror=True, density_factor=lambda t: 2.0))
    cold = m.SourceSinkModel(params(top_shell_mirror=True))
    np.testing.assert_allclose(hot.top_inflow_rates(0.0), 2.0 * cold.top_inflow_rates(0.0), rtol=1e-15)


def test_per_shell_disposal_matches_scalar_disposal_shell_by_shell():
    """A disposal fraction given per shell acts in each shell as the same scalar would."""
    pm = np.linspace(0.5, 0.99, 36)
    y = np.random.default_rng(1).uniform(10.0, 100.0, 3 * 36)
    varying = m.SourceSinkModel(params(disposal_fraction=pm, launch_S=launches()))
    k = 7
    scalar = m.SourceSinkModel(params(disposal_fraction=float(pm[k]), launch_S=launches()))
    rv, rs = varying.rhs(0.0, y).reshape(3, 36), scalar.rhs(0.0, y).reshape(3, 36)
    np.testing.assert_allclose(rv[:, k], rs[:, k])
    jv, js = varying.jacobian(0.0, y), scalar.jacobian(0.0, y)
    np.testing.assert_allclose(jv[36 + k], js[36 + k])
    x = y.reshape(3, 36)
    lifetime = varying.params.lifetime_yr
    assert varying.tally_rates(0.0, y)[3] == pytest.approx(np.sum(pm * x[0]) / lifetime)
    np.testing.assert_allclose(varying.tally_gradient(0.0, y)[3, :36], pm / lifetime)
