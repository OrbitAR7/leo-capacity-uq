"""Launch scenarios: fleets added to the 2021-2025 launch rate."""

from __future__ import annotations

import dataclasses

import numpy as np
import pytest

from leo_capacity_uq import model as m
from leo_capacity_uq import priors, projection
from leo_capacity_uq.collisions import S
from leo_capacity_uq.shells import ShellGrid

GRID = ShellGrid.uniform(200.0, 2000.0, 36)
NOMINAL = {i.name: i.nominal for i in priors.PROJECTION_INPUTS} | {"delta": 10.0}


def _setup(rule="none", added=()):
    k = GRID.n
    x0 = np.zeros((3, k))
    x0[S, 8] = 1000.0
    launch = np.zeros(k)
    launch[8] = 200.0
    share = np.zeros(k)
    share[8] = 0.5
    return projection.Setup(GRID, x0, launch, np.zeros(k), constellation_share=share, rule=rule, added=added)


def _fleet(n, shell, years):
    w = np.zeros(GRID.n)
    w[shell] = 1.0
    return projection.AddedFleet(n=n, weights=w, years=years)


def test_added_launch_rate_is_deployment_then_replacement():
    f = _fleet(1000.0, 3, 10.0)
    assert projection.added_launches(f, 5.0, 2.0)[3] == pytest.approx(100.0)
    assert projection.added_launches(f, 5.0, 12.0)[3] == pytest.approx(200.0)
    assert projection.added_launches(f, 5.0, 12.0).sum() == pytest.approx(200.0)


def test_no_fleet_leaves_the_parameters_unchanged():
    a = projection.parameters(_setup(), NOMINAL)
    b = projection.parameters(_setup(added=()), NOMINAL)
    assert np.array_equal(a.launch_S, b.launch_S) and np.array_equal(a.disposal_fraction, b.disposal_fraction)


def test_fleet_size_tends_to_n_without_collisions():
    # Active satellites are drag-free and retire at S/τ, so with launches λ + L(t)
    # the shell holds λτ + n once the added fleet is in replacement.
    n = 5000.0
    base = _setup()
    fleet = _setup(added=(_fleet(n, 12, 10.0),))
    v = dict(NOMINAL)
    tau = v["lifetime"]
    run = lambda s: m.simulate(m.SourceSinkModel(projection.parameters(s, v)), s.x0, (0.0, 120.0),
                               t_eval=[120.0], rtol=1e-9, atol=1e-6)
    s0 = run(base).x[-1, S].sum()
    s1 = run(fleet).x[-1, S].sum()
    assert s1 - s0 == pytest.approx(n, rel=1e-3)
    assert run(fleet).x[-1, S, 12] == pytest.approx(n, rel=1e-3)
    assert s0 == pytest.approx(200.0 * tau, rel=1e-3)


def test_disposal_mixes_the_launch_streams():
    v = dict(NOMINAL)
    p = projection.parameters(_setup(added=(_fleet(1000.0, 8, 10.0),)), v)
    pm = p.disposal_fraction(5.0)
    base = 0.5 * v["disposal_constellation"] + 0.5 * v["disposal_other"]
    # shell 8: 200/yr at the base mix, 100/yr of added constellation satellites
    assert pm[8] == pytest.approx((200 * base + 100 * v["disposal_constellation"]) / 300)
    assert pm[3] == pytest.approx(v["disposal_other"])  # no launches there: base value (share 0)


def test_model_accepts_callable_per_shell_disposal():
    s = _setup(added=(_fleet(1000.0, 8, 10.0),))
    mod = m.SourceSinkModel(projection.parameters(s, NOMINAL))
    assert mod.disposal(1.0).shape == (GRID.n,)
    J = mod.jacobian(1.0, s.x0.ravel())
    assert np.isfinite(J).all()


def test_projection_runs_with_a_fleet_under_both_rules():
    for rule in ("breakup_model", "mocat3"):
        s = dataclasses.replace(_setup(rule=rule), added=(_fleet(20000.0, 10, 5.0),))
        out, runaway = projection.run(s, NOMINAL)
        assert np.isfinite(out).all() and isinstance(runaway, bool)
