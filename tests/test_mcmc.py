"""DRAM sampler and diagnostics against targets with known moments."""

from __future__ import annotations

import numpy as np
import pytest

from leo_capacity_uq import mcmc


def _gaussian(mean, cov):
    prec = np.linalg.inv(cov)

    def logp(x):
        r = x - mean
        return float(-0.5 * r @ prec @ r)

    return logp


def _chains(logp, d, m, n, seed, start_scale=3.0, **kw):
    rng = np.random.default_rng(seed)
    out = []
    for _ in range(m):
        x0 = start_scale * rng.standard_normal(d)
        out.append(mcmc.dram(logp, x0, n, 0.1 * np.eye(d), rng, **kw))
    return out


def test_correlated_gaussian_moments():
    mean = np.array([1.0, -2.0, 0.5])
    a = np.array([[1.0, 0.0, 0.0], [0.9, 0.5, 0.0], [0.2, -0.3, 0.3]])
    cov = a @ a.T
    res = _chains(_gaussian(mean, cov), 3, 4, 20000, seed=1)
    x = np.concatenate([r.samples[5000:] for r in res])
    assert np.allclose(x.mean(axis=0), mean, atol=0.06)
    assert np.allclose(np.cov(x.T), cov, atol=0.06)
    # Adapted proposal close to 2.38^2/d times the target covariance.
    assert np.allclose(res[0].covariance, 2.38**2 / 3 * cov, atol=0.15)
    for r in res:
        # First-stage acceptance near the optimum for this scaling (about 0.3 in three dimensions).
        assert 0.2 < r.accepted_first / len(r.logp) < 0.5


def test_banana_moments():
    b, s1 = 0.03, 10.0
    res = _chains(lambda x: mcmc.banana_logpdf(x, b, s1), 2, 6, 30000, seed=2)
    x = np.concatenate([r.samples[10000:] for r in res])
    assert abs(x[:, 0].mean()) < 0.8
    assert abs(x[:, 1].mean()) < 0.6
    assert x[:, 0].var() == pytest.approx(s1**2, rel=0.12)
    assert x[:, 1].var() == pytest.approx(1 + 2 * b**2 * s1**4, rel=0.2)


def test_delayed_rejection_raises_acceptance():
    """On a narrow target with a too-wide fixed proposal, the second stage accepts moves the first rejects."""
    logp = _gaussian(np.zeros(2), np.diag([0.01, 0.01]))
    rng = np.random.default_rng(3)
    plain = mcmc.dram(logp, np.zeros(2), 3000, np.eye(2), rng, adapt_start=10**9, delayed_rejection=False)
    rng = np.random.default_rng(3)
    dr = mcmc.dram(logp, np.zeros(2), 3000, np.eye(2), rng, adapt_start=10**9, dr_scale=0.1)
    assert dr.accepted_second > 0
    assert dr.acceptance > 2 * plain.acceptance
    assert plain.evaluations == 3001
    assert dr.evaluations > plain.evaluations


def test_delayed_rejection_targets_the_right_distribution():
    """Fixed proposals (no adaptation), so the chain is exactly Markov: DR must leave N(0, 1) invariant."""
    logp = _gaussian(np.zeros(1), np.eye(1))
    rng = np.random.default_rng(4)
    r = mcmc.dram(logp, np.zeros(1), 200000, np.array([[25.0]]), rng, adapt_start=10**9, dr_scale=0.2)
    x = r.samples[:, 0]
    assert abs(x.mean()) < 0.03
    assert x.var() == pytest.approx(1.0, rel=0.03)
    assert r.accepted_second > 0.1 * len(x)


def test_starting_point_must_be_finite():
    with pytest.raises(ValueError):
        mcmc.dram(lambda x: -np.inf, np.zeros(2), 10, np.eye(2), np.random.default_rng(0))


def test_rejects_outside_support():
    """A target with bounded support: no sample leaves it."""
    def logp(x):
        return 0.0 if np.all(np.abs(x) < 1) else -np.inf

    r = mcmc.dram(logp, np.zeros(2), 5000, 0.5 * np.eye(2), np.random.default_rng(5))
    assert np.all(np.abs(r.samples) < 1)
    assert np.all(np.isfinite(r.logp))


def test_rhat_of_mixed_and_separated_chains():
    rng = np.random.default_rng(6)
    same = rng.standard_normal((4, 2000, 2))
    assert np.all(np.abs(mcmc.split_rhat(same) - 1.0) < 0.01)
    shifted = same + np.array([0.0, 0.0, 0.0, 2.0])[:, None, None]
    assert np.all(mcmc.split_rhat(shifted) > 1.1)
    # A trend inside each chain is caught by splitting.
    trend = same + np.linspace(-1.0, 1.0, 2000)[None, :, None]
    assert np.all(mcmc.split_rhat(trend) > 1.1)


def test_ess_of_independent_and_ar1_draws():
    rng = np.random.default_rng(7)
    m, n = 4, 5000
    iid = rng.standard_normal((m, n))
    assert mcmc.effective_sample_size(iid) == pytest.approx(m * n, rel=0.1)
    rho = 0.8
    x = np.zeros((m, n))
    e = rng.standard_normal((m, n))
    for t in range(1, n):
        x[:, t] = rho * x[:, t - 1] + np.sqrt(1 - rho**2) * e[:, t]
    expected = m * n * (1 - rho) / (1 + rho)
    assert mcmc.effective_sample_size(x) == pytest.approx(expected, rel=0.15)
    both = mcmc.effective_sample_size(np.stack([iid, x], axis=-1))
    assert both.shape == (2,)
