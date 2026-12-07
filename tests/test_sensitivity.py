"""Saltelli estimators against the Ishigami function, and Morris screening against functions with known effects.

Statistical tests use fixed seeds. The Ishigami check requires each analytic
index to lie inside its 95% bootstrap interval; a second check bounds the
absolute error at N = 2^14 by 0.02, about five times the bootstrap standard
error of the total indices at that size.
"""

from __future__ import annotations

import numpy as np
import pytest

from leo_capacity_uq import sensitivity as sa


@pytest.fixture(scope="module")
def ishigami_result():
    design = sa.saltelli_design(3, 2**14, seed=7)
    fa, fb, fab = sa.evaluate(sa.ishigami, design)
    return sa.sobol_indices(fa, fb, fab, n_boot=500, seed=1)


def test_analytic_ishigami_values():
    first, total = sa.ishigami_indices()
    np.testing.assert_allclose(first, [0.3139, 0.4424, 0.0], atol=5e-5)
    np.testing.assert_allclose(total, [0.5576, 0.4424, 0.2437], atol=5e-5)


def test_ishigami_indices_inside_bootstrap_intervals(ishigami_result):
    first, total = sa.ishigami_indices()
    r = ishigami_result
    assert np.all((r.first_ci[:, 0] <= first) & (first <= r.first_ci[:, 1]))
    assert np.all((r.total_ci[:, 0] <= total) & (total <= r.total_ci[:, 1]))


def test_ishigami_error_small(ishigami_result):
    first, total = sa.ishigami_indices()
    assert np.max(np.abs(ishigami_result.first - first)) < 0.02
    assert np.max(np.abs(ishigami_result.total - total)) < 0.02
    assert np.all(ishigami_result.first_ci[:, 1] - ishigami_result.first_ci[:, 0] < 0.1)


def test_grouped_indices_of_additive_function():
    # f = x0 + x1 + 2 x2 on [0,1]^3: variances 1/12, 1/12, 4/12; group {0, 1} has 2/6.
    design = sa.saltelli_design(3, 2**12, seed=3, groups=[[0, 1], [2]])
    fa, fb, fab = sa.evaluate(lambda u: u[:, 0] + u[:, 1] + 2 * u[:, 2], design)
    r = sa.sobol_indices(fa, fb, fab, n_boot=200)
    np.testing.assert_allclose(r.first, [1 / 3, 2 / 3], atol=0.02)
    np.testing.assert_allclose(r.total, [1 / 3, 2 / 3], atol=0.02)


def test_design_shapes_and_split():
    d = sa.saltelli_design(4, 8, seed=0)
    pts = d.points()
    assert pts.shape == (8 * 6, 4) and np.all((pts >= 0) & (pts <= 1))
    np.testing.assert_array_equal(d.AB[2][:, 2], d.B[:, 2])
    np.testing.assert_array_equal(d.AB[2][:, [0, 1, 3]], d.A[:, [0, 1, 3]])
    fa, fb, fab = d.split(np.arange(48.0))
    assert fa.shape == (8,) and fb.shape == (8,) and fab.shape == (4, 8)
    with pytest.raises(ValueError):
        d.split(np.zeros(10))


def test_design_validation():
    with pytest.raises(ValueError):
        sa.saltelli_design(3, 100, seed=0)
    with pytest.raises(ValueError):
        sa.saltelli_design(3, 64, seed=0, groups=[[0], [1]])
    with pytest.raises(ValueError):
        sa.sobol_indices(np.ones(8), np.ones(8), np.ones((2, 8)))


def test_morris_linear_function_exact():
    c = np.array([3.0, -2.0, 0.0, 0.5])
    x = sa.morris_design(4, r=20, levels=4, seed=2)
    res = sa.morris_effects(x, x @ c, 4)
    np.testing.assert_allclose(res.mu, c, atol=1e-12)
    np.testing.assert_allclose(res.mu_star, np.abs(c), atol=1e-12)
    np.testing.assert_allclose(res.sigma, 0.0, atol=1e-12)


def test_morris_separates_linear_nonlinear_and_interaction():
    x = sa.morris_design(3, r=40, levels=4, seed=5)
    f = x[:, 0] + x[:, 1] ** 2 + 0.0 * x[:, 2]
    res = sa.morris_effects(x, f, 3)
    assert res.sigma[0] < 1e-12 and res.sigma[1] > 0.1 and res.mu_star[2] == 0.0
    g = x[:, 0] * x[:, 1]
    res = sa.morris_effects(x, g, 3)
    assert res.sigma[0] > 0.1 and res.sigma[1] > 0.1


def test_morris_design_moves_one_input_per_step():
    x = sa.morris_design(5, r=10, levels=6, seed=1)
    assert x.shape == (60, 5) and np.all((x >= -1e-12) & (x <= 1 + 1e-12))
    delta = 6 / (2 * 5)
    for t in range(10):
        steps = np.diff(x[t * 6:(t + 1) * 6], axis=0)
        assert np.all(np.count_nonzero(np.abs(steps) > 1e-12, axis=1) == 1)
        np.testing.assert_allclose(np.abs(steps).sum(axis=1), delta)
    with pytest.raises(ValueError):
        sa.morris_design(3, 2, levels=3, seed=0)


def test_morris_detects_ishigami_interaction():
    x = sa.morris_design(3, r=100, levels=8, seed=11)
    res = sa.morris_effects(x, sa.ishigami(x), 3)
    # x3 acts only through its interaction with x1: zero mean effect, non-zero spread.
    assert res.mu_star[2] > 1.0 and res.sigma[2] > 1.0
    assert abs(res.mu[2]) < 0.5 * res.mu_star[2]


def test_indices_do_not_depend_on_an_additive_constant():
    # Without centring, the first-order estimator's variance grows with the
    # squared output mean; with it, shifting the output changes nothing.
    design = sa.saltelli_design(3, 2**10, seed=4)
    fa, fb, fab = sa.evaluate(sa.ishigami, design)
    a = sa.sobol_indices(fa, fb, fab, n_boot=200, seed=2)
    b = sa.sobol_indices(fa + 1e4, fb + 1e4, fab + 1e4, n_boot=200, seed=2)
    np.testing.assert_allclose(b.first, a.first, atol=1e-8)
    np.testing.assert_allclose(b.first_ci, a.first_ci, atol=1e-8)
    np.testing.assert_allclose(b.total, a.total, atol=1e-8)


def test_shared_interaction_of_ishigami_pairs():
    # Only x1 and x3 interact: the shared part is S_13 = S_T3, and zero for the other pairs.
    design = sa.saltelli_design(3, 2**14, seed=11)
    fa, fb, fab = sa.evaluate(sa.ishigami, design)
    s13 = sa.ishigami_indices()[1][2]
    est, ci = sa.shared_interaction(fa, fb, fab, 0, 2, n_boot=300, seed=1)
    assert est == pytest.approx(s13, abs=0.02)
    assert ci[0] <= s13 <= ci[1]
    for g, h in ((0, 1), (1, 2)):
        est, ci = sa.shared_interaction(fa, fb, fab, g, h, n_boot=300, seed=1)
        assert abs(est) < 0.02 and ci[0] <= 0.0 <= ci[1]


def test_first_order_sum_interval_of_additive_and_product_functions():
    design = sa.saltelli_design(2, 2**13, seed=5)
    fa, fb, fab = sa.evaluate(lambda u: u[:, 0] + u[:, 1], design)
    r = sa.sobol_indices(fa, fb, fab, n_boot=300)
    assert r.first_sum_ci[0] <= 1.0 <= r.first_sum_ci[1]
    # A product of two centred inputs has no first-order effects at all.
    fa, fb, fab = sa.evaluate(lambda u: (u[:, 0] - 0.5) * (u[:, 1] - 0.5), design)
    r = sa.sobol_indices(fa, fb, fab, n_boot=300)
    assert r.first_sum_ci[1] < 0.1
    est, _ = sa.shared_interaction(fa, fb, fab, 0, 1, n_boot=100)
    assert est == pytest.approx(1.0, abs=0.05)
