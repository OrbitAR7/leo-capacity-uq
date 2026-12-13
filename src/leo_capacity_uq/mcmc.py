"""Delayed-rejection adaptive Metropolis (DRAM) and convergence diagnostics.

Written from the published descriptions:

- Adaptive Metropolis: Haario, Saksman and Tamminen (2001), Bernoulli 7(2),
  223-242. The proposal covariance is s_d (Cov(x_0..x_{t-1}) + eps I) with
  s_d = 2.38^2 / d, updated from the whole chain history.
- Delayed rejection with two stages: Haario, Laine, Mira and Saksman (2006),
  Statistics and Computing 16, 339-354, Section 2. After a first-stage
  rejection a second proposal is drawn with the covariance scaled by
  ``dr_scale^2`` and accepted with the probability that keeps detailed
  balance.
- Split R-hat and effective sample size: Gelman et al., Bayesian Data
  Analysis, 3rd ed. (2013), Section 11.4-11.5 (split chains, Geyer's initial
  monotone sequence for the autocorrelation sum).

Everything works on an unconstrained vector; mapping to bounded parameters is
the caller's job.
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray

__all__ = ["ChainResult", "dram", "split_rhat", "effective_sample_size", "banana_logpdf"]


@dataclass(frozen=True)
class ChainResult:
    """One chain.

    Attributes
    ----------
    samples : ndarray, shape (n, d)
        States after each iteration (the starting point is not included).
    logp : ndarray, shape (n,)
        Log target at each state.
    accepted_first, accepted_second : int
        Moves accepted at the first and the second (delayed-rejection) stage.
    evaluations : int
        Calls to the log target, including the one at the start.
    covariance : ndarray, shape (d, d)
        Proposal covariance at the end.
    """

    samples: NDArray[np.float64]
    logp: NDArray[np.float64]
    accepted_first: int
    accepted_second: int
    evaluations: int
    covariance: NDArray[np.float64]

    @property
    def acceptance(self) -> float:
        return (self.accepted_first + self.accepted_second) / len(self.logp)


def dram(
    logp: Callable[[NDArray[np.float64]], float],
    x0: NDArray[np.float64],
    n: int,
    cov0: NDArray[np.float64],
    rng: np.random.Generator,
    adapt_start: int = 200,
    adapt_every: int = 10,
    dr_scale: float = 0.2,
    delayed_rejection: bool = True,
    eps: float = 1e-8,
    callback: Callable[[int, NDArray[np.float64], float], None] | None = None,
) -> ChainResult:
    """Run one DRAM chain of ``n`` iterations from ``x0``.

    Parameters
    ----------
    logp : callable
        Log target density up to a constant; may return -inf.
    x0 : ndarray, shape (d,)
        Starting point, with finite ``logp``.
    n : int
        Iterations.
    cov0 : ndarray, shape (d, d)
        Proposal covariance until adaptation starts.
    rng : numpy Generator
    adapt_start : int
        Iteration from which the covariance is the scaled chain covariance.
    adapt_every : int
        Iterations between covariance updates.
    dr_scale : float
        Second-stage proposal scale relative to the first.
    delayed_rejection : bool
        False gives plain adaptive Metropolis.
    eps : float
        Regularisation added to the chain covariance.
    callback : callable, optional
        Called as ``callback(i, x, logp)`` after each iteration.
    """
    x = np.asarray(x0, float).copy()
    d = x.size
    lp = float(logp(x))
    if not np.isfinite(lp):
        raise ValueError("log target is not finite at the starting point")
    evals = 1
    sd = 2.38**2 / d
    cov = np.asarray(cov0, float).copy()
    chol = np.linalg.cholesky(cov)
    # Running mean and scatter of the chain (Welford).
    mean = x.copy()
    scatter = np.zeros((d, d))
    count = 1
    out = np.empty((n, d))
    out_lp = np.empty(n)
    acc1 = acc2 = 0
    for i in range(n):
        y1 = x + chol @ rng.standard_normal(d)
        lp1 = float(logp(y1))
        evals += 1
        a1 = _accept_prob(lp1 - lp)
        if rng.random() < a1:
            x, lp = y1, lp1
            acc1 += 1
        elif delayed_rejection:
            y2 = x + dr_scale * (chol @ rng.standard_normal(d))
            lp2 = float(logp(y2))
            evals += 1
            if np.isfinite(lp2):
                # alpha_2 = pi(y2) q1(y2, y1) (1 - alpha_1(y2, y1)) / [pi(x) q1(x, y1) (1 - alpha_1(x, y1))];
                # q2 is symmetric and cancels.
                num = 1.0 - _accept_prob(lp1 - lp2)
                den = 1.0 - a1
                if num > 0.0 and den > 0.0:
                    zx = np.linalg.solve(chol, y1 - x)
                    zy = np.linalg.solve(chol, y1 - y2)
                    log_q = -0.5 * (zy @ zy) + 0.5 * (zx @ zx)
                    log_a2 = lp2 - lp + log_q + np.log(num) - np.log(den)
                    if np.log(rng.random()) < log_a2:
                        x, lp = y2, lp2
                        acc2 += 1
        out[i], out_lp[i] = x, lp
        count += 1
        delta = x - mean
        mean += delta / count
        scatter += np.outer(delta, x - mean)
        if i + 1 >= adapt_start and (i + 1) % adapt_every == 0:
            c = sd * (scatter / (count - 1) + eps * np.eye(d))
            try:
                chol = np.linalg.cholesky(c)
                cov = c
            except np.linalg.LinAlgError:
                pass
        if callback is not None:
            callback(i, x, lp)
    return ChainResult(samples=out, logp=out_lp, accepted_first=acc1, accepted_second=acc2, evaluations=evals,
                       covariance=cov)


def _accept_prob(log_ratio: float) -> float:
    if not np.isfinite(log_ratio):
        return 0.0 if log_ratio < 0 or np.isnan(log_ratio) else 1.0
    return float(min(1.0, np.exp(min(log_ratio, 0.0))))


def _split(chains: NDArray[np.float64]) -> NDArray[np.float64]:
    """(m, n, ...) chains -> (2m, n // 2, ...) half-chains."""
    chains = np.asarray(chains, float)
    h = chains.shape[1] // 2
    return np.concatenate([chains[:, :h], chains[:, chains.shape[1] - h:]], axis=0)


def split_rhat(chains: NDArray[np.float64]) -> NDArray[np.float64]:
    """Split R-hat of each parameter.

    Parameters
    ----------
    chains : ndarray, shape (m, n) or (m, n, d)
        m chains of n draws (warm-up already removed).
    """
    c = _split(chains)
    n = c.shape[1]
    w = c.var(axis=1, ddof=1).mean(axis=0)
    b = n * c.mean(axis=1).var(axis=0, ddof=1)
    var_plus = (n - 1) / n * w + b / n
    return np.sqrt(var_plus / w)


def effective_sample_size(chains: NDArray[np.float64]) -> NDArray[np.float64]:
    """Effective sample size of each parameter over all chains.

    Uses split chains, the multi-chain autocorrelation estimate of BDA3
    Eq. 11.7 and Geyer's initial monotone sequence to truncate the sum.

    Parameters
    ----------
    chains : ndarray, shape (m, n) or (m, n, d)
    """
    c = _split(chains)
    squeeze = c.ndim == 2
    if squeeze:
        c = c[..., None]
    m, n, d = c.shape
    out = np.empty(d)
    for j in range(d):
        x = c[:, :, j]
        w = x.var(axis=1, ddof=1).mean()
        var_plus = (n - 1) / n * w + x.mean(axis=1).var(ddof=1)
        if var_plus <= 0:
            out[j] = m * n
            continue
        xc = x - x.mean(axis=1, keepdims=True)
        f = np.fft.rfft(xc, n=2 * n, axis=1)
        acov = np.fft.irfft(f * np.conj(f), axis=1)[:, :n] / n  # biased autocovariance per chain
        rho = 1.0 - (w - acov.mean(axis=0)) / var_plus
        rho[0] = 1.0
        # Geyer: sum adjacent pairs while positive, and keep the pair sums monotone.
        total = 0.0
        prev = np.inf
        for t in range(0, n - 1, 2):
            pair = rho[t] + rho[t + 1]
            if pair <= 0:
                break
            pair = min(pair, prev)
            total += pair
            prev = pair
        tau = -1.0 + 2.0 * total
        out[j] = m * n / max(tau, 1.0 / np.log10(m * n))
    return out[0] if squeeze else out


def banana_logpdf(x: NDArray[np.float64], b: float = 0.03, sigma1: float = 10.0) -> float:
    """Twisted Gaussian of Haario et al. (1999): x -> (x1, x2 + b x1^2 - b sigma1^2) is N(0, diag(sigma1^2, 1, ...)).

    Its exact moments: E[x] = 0, Var[x1] = sigma1^2, Var[x2] = 1 + 2 b^2 sigma1^4.
    """
    x = np.asarray(x, float)
    y2 = x[1] + b * x[0] ** 2 - b * sigma1**2
    return float(-0.5 * (x[0] ** 2 / sigma1**2 + y2**2 + np.sum(x[2:] ** 2)))
