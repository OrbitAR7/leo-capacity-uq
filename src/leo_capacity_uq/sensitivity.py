"""Global sensitivity analysis: Saltelli sampling with Sobol' indices, and Morris screening.

Inputs live on the unit hypercube; mapping them to physical ranges is the
caller's job. Outputs are real numbers (one model output per call; vector
outputs are handled column by column).

Methods
-------
- Design: matrices A and B of N rows from a scrambled Sobol' sequence in 2d
  dimensions, and AB_g equal to A with the columns of group g taken from B
  (Saltelli et al., Comput. Phys. Commun. 181, 2010, Section 3).
- First-order index: S_g = mean(f_B (f_ABg - f_A)) / V (Saltelli et al. 2010,
  Table 2, estimator (b)).
- Total index: S_Tg = mean((f_A - f_ABg)^2) / (2 V) (Jansen 1999; Saltelli
  et al. 2010, Table 2, estimator (f)).
- V is the variance of the pooled f_A and f_B. Outputs are centred on the
  pooled mean before the first-order estimator is applied, which leaves its
  expectation unchanged and removes a variance term proportional to the
  squared output mean.
- Shared interaction of two groups g and h: S_Tg + S_Th - S_T{g,h}, the share
  of variance in terms that involve both. S_T{g,h} uses the same Jansen form
  on f_ABg and f_ABh, which share every column except g and h.
- Confidence intervals: percentile bootstrap over the N rows. Resampling rows
  ignores the stratification of the Sobol' sequence, so the intervals are
  conservative.
- Morris: r trajectories on a p-level grid with step Delta = p / (2 (p - 1))
  (Morris, Technometrics 33, 1991); summary statistics mu, mu* (mean absolute
  elementary effect; Campolongo, Cariboni and Saltelli, Environ. Model. Softw.
  22, 2007) and sigma.
"""

from __future__ import annotations

from collections.abc import Callable, Sequence
from dataclasses import dataclass

import numpy as np
from numpy.typing import NDArray
from scipy.stats import qmc

__all__ = [
    "SaltelliDesign",
    "SobolResult",
    "MorrisResult",
    "saltelli_design",
    "sobol_indices",
    "shared_interaction",
    "morris_design",
    "morris_effects",
    "ishigami",
    "ishigami_indices",
]


@dataclass(frozen=True)
class SaltelliDesign:
    """Points to evaluate for a Saltelli estimate.

    Attributes
    ----------
    A, B : ndarray, shape (N, d)
        Base matrices on the unit hypercube.
    AB : ndarray, shape (G, N, d)
        A with the columns of group g replaced by those of B.
    groups : list of list of int
        Column indices of each group.
    """

    A: NDArray[np.float64]
    B: NDArray[np.float64]
    AB: NDArray[np.float64]
    groups: list[list[int]]

    def points(self) -> NDArray[np.float64]:
        """All points stacked as [A; B; AB_0; ...; AB_{G-1}], shape (N (G + 2), d)."""
        return np.vstack([self.A, self.B, *self.AB])

    def split(self, f: NDArray[np.float64]) -> tuple[NDArray, NDArray, NDArray]:
        """Split outputs evaluated at :meth:`points` into (f_A, f_B, f_AB).

        ``f`` has shape (N (G + 2),) or (N (G + 2), m) for m outputs.
        """
        n, g = self.A.shape[0], len(self.groups)
        f = np.asarray(f, dtype=float)
        if f.shape[0] != n * (g + 2):
            raise ValueError(f"expected {n * (g + 2)} outputs, got {f.shape[0]}")
        fa, fb = f[:n], f[n:2 * n]
        fab = f[2 * n:].reshape((g, n) + f.shape[1:])
        return fa, fb, fab


def saltelli_design(
    d: int, n: int, seed: int, groups: Sequence[Sequence[int]] | None = None
) -> SaltelliDesign:
    """Saltelli design with N = ``n`` base rows (a power of two) in ``d`` dimensions.

    ``groups`` partitions the columns; default one group per column.
    """
    if n < 2 or n & (n - 1):
        raise ValueError("n must be a power of two (balance of the Sobol' sequence)")
    gr = [list(g) for g in (groups if groups is not None else [[i] for i in range(d)])]
    if sorted(i for g in gr for i in g) != list(range(d)):
        raise ValueError("groups must partition the columns 0..d-1")
    x = qmc.Sobol(2 * d, scramble=True, seed=seed).random(n)
    A, B = x[:, :d], x[:, d:]
    AB = np.repeat(A[None], len(gr), axis=0)
    for k, g in enumerate(gr):
        AB[k][:, g] = B[:, g]
    return SaltelliDesign(A=A, B=B, AB=AB, groups=gr)


@dataclass(frozen=True)
class SobolResult:
    """First-order and total indices with bootstrap intervals, one entry per group.

    Attributes
    ----------
    first, total : ndarray, shape (G,)
        Point estimates.
    first_ci, total_ci : ndarray, shape (G, 2)
        Percentile bootstrap intervals at level ``level``.
    first_sum_ci : ndarray, shape (2,)
        Bootstrap interval of the sum of the first-order indices.
    variance : float
        Output variance.
    n : int
        Base sample size N.
    level : float
        Interval level.
    """

    first: NDArray[np.float64]
    total: NDArray[np.float64]
    first_ci: NDArray[np.float64]
    total_ci: NDArray[np.float64]
    first_sum_ci: NDArray[np.float64]
    variance: float
    n: int
    level: float


def _estimates(fa, fb, fab):
    # Centre on the pooled mean first: the first-order estimator is unbiased
    # either way, but its variance grows with the square of the output mean.
    pooled = np.concatenate([fa, fb], axis=-1)
    mu = pooled.mean(axis=-1, keepdims=True)
    fa, fb, fab = fa - mu, fb - mu, fab - mu[None]
    v = np.var(pooled, axis=-1, ddof=1)
    s1 = np.mean(fb[None] * (fab - fa[None]), axis=-1) / v
    st = 0.5 * np.mean((fa[None] - fab) ** 2, axis=-1) / v
    return s1, st, v


def sobol_indices(
    fa: NDArray[np.float64], fb: NDArray[np.float64], fab: NDArray[np.float64],
    *, n_boot: int = 1000, level: float = 0.95, seed: int = 0,
) -> SobolResult:
    """Sobol' indices from outputs at A, B and AB_g (one scalar output).

    Raises
    ------
    ValueError
        If the output has zero variance.
    """
    fa, fb, fab = (np.asarray(a, dtype=float) for a in (fa, fb, fab))
    n = fa.size
    if not np.var(np.concatenate([fa, fb]), ddof=1) > 0:
        raise ValueError("output variance is zero; indices are undefined")
    s1, st, v = _estimates(fa, fb, fab)
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, n, size=(n_boot, n))
    # fab[:, idx] has shape (G, n_boot, n); the estimates come back as (G, n_boot).
    bs1, bst, _ = _estimates(fa[idx], fb[idx], fab[:, idx])
    q = [(1 - level) / 2 * 100, (1 + level) / 2 * 100]
    return SobolResult(
        first=s1, total=st,
        first_ci=np.percentile(bs1, q, axis=1).T, total_ci=np.percentile(bst, q, axis=1).T,
        first_sum_ci=np.percentile(bs1.sum(axis=0), q), variance=float(v), n=n, level=level,
    )


def _shared(fa, fb, fab, g, h):
    pooled = np.concatenate([fa, fb], axis=-1)
    v = np.var(pooled, axis=-1, ddof=1)
    st_g = 0.5 * np.mean((fa - fab[g]) ** 2, axis=-1)
    st_h = 0.5 * np.mean((fa - fab[h]) ** 2, axis=-1)
    st_gh = 0.5 * np.mean((fab[g] - fab[h]) ** 2, axis=-1)
    return (st_g + st_h - st_gh) / v


def shared_interaction(
    fa: NDArray[np.float64], fb: NDArray[np.float64], fab: NDArray[np.float64], g: int, h: int,
    *, n_boot: int = 1000, level: float = 0.95, seed: int = 0,
) -> tuple[float, NDArray[np.float64]]:
    """Share of output variance in terms that involve both group g and group h.

    Equal to S_Tg + S_Th - S_T{g,h}; for a model with interactions only
    between pairs it is the second-order index S_gh. Returns the estimate and
    its percentile bootstrap interval.
    """
    fa, fb, fab = (np.asarray(a, dtype=float) for a in (fa, fb, fab))
    est = float(_shared(fa, fb, fab, g, h))
    rng = np.random.default_rng(seed)
    idx = rng.integers(0, fa.size, size=(n_boot, fa.size))
    boot = _shared(fa[idx], fb[idx], fab[:, idx], g, h)
    q = [(1 - level) / 2 * 100, (1 + level) / 2 * 100]
    return est, np.percentile(boot, q)


def morris_design(d: int, r: int, levels: int, seed: int) -> NDArray[np.float64]:
    """``r`` Morris trajectories of d + 1 points on a ``levels``-level grid in [0, 1]^d.

    Each trajectory changes one input at a time by +-Delta, Delta =
    levels / (2 (levels - 1)), in random order (Morris 1991). Returns shape
    (r (d + 1), d).
    """
    if levels < 2 or levels % 2:
        raise ValueError("levels must be even and at least 2")
    rng = np.random.default_rng(seed)
    delta = levels / (2 * (levels - 1))
    grid = np.arange(levels // 2) / (levels - 1)  # starting levels that allow +Delta
    out = []
    for _ in range(r):
        x = rng.choice(grid, size=d)
        sign = rng.choice([-1.0, 1.0], size=d)
        x = np.where(sign < 0, x + delta, x)  # start high where the step goes down
        traj = [x.copy()]
        for i in rng.permutation(d):
            x = x.copy()
            x[i] += sign[i] * delta
            traj.append(x)
        out.append(np.array(traj))
    return np.vstack(out)


@dataclass(frozen=True)
class MorrisResult:
    """Morris statistics per input: mean, mean absolute and standard deviation of the elementary effects."""

    mu: NDArray[np.float64]
    mu_star: NDArray[np.float64]
    sigma: NDArray[np.float64]
    r: int


def morris_effects(x: NDArray[np.float64], f: NDArray[np.float64], d: int) -> MorrisResult:
    """Elementary effects from a :func:`morris_design` and its outputs.

    Effects are (f(x + Delta e_i) - f(x)) / Delta in unit-cube coordinates.
    """
    x, f = np.asarray(x, float), np.asarray(f, float)
    r = x.shape[0] // (d + 1)
    ee = np.zeros((r, d))
    for t in range(r):
        xs, fs = x[t * (d + 1):(t + 1) * (d + 1)], f[t * (d + 1):(t + 1) * (d + 1)]
        for k in range(d):
            step = xs[k + 1] - xs[k]
            i = int(np.flatnonzero(step)[0])
            ee[t, i] = (fs[k + 1] - fs[k]) / step[i]
    return MorrisResult(mu=ee.mean(0), mu_star=np.abs(ee).mean(0), sigma=ee.std(0, ddof=1), r=r)


def ishigami(u: NDArray[np.float64], a: float = 7.0, b: float = 0.1) -> NDArray[np.float64]:
    """Ishigami function with inputs mapped from [0, 1]^3 to [-pi, pi]^3.

    f = sin x1 + a sin^2 x2 + b x3^4 sin x1 (Ishigami and Homma 1990).
    """
    x = np.pi * (2.0 * np.asarray(u, float) - 1.0)
    return np.sin(x[:, 0]) + a * np.sin(x[:, 1]) ** 2 + b * x[:, 2] ** 4 * np.sin(x[:, 0])


def ishigami_indices(a: float = 7.0, b: float = 0.1) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
    """Analytic first-order and total indices of :func:`ishigami` (inputs uniform on [-pi, pi]).

    V = a^2/8 + b pi^4/5 + b^2 pi^8/18 + 1/2, V1 = (1 + b pi^4/5)^2 / 2,
    V2 = a^2/8, V3 = 0, V13 = b^2 pi^8 (1/18 - 1/50) (Sobol' and Levitan 1999;
    Saltelli et al. 2010, Section 4).
    """
    p4, p8 = np.pi**4, np.pi**8
    v = a**2 / 8 + b * p4 / 5 + b**2 * p8 / 18 + 0.5
    v1 = 0.5 * (1 + b * p4 / 5) ** 2
    v2 = a**2 / 8
    v13 = b**2 * p8 * (1 / 18 - 1 / 50)
    first = np.array([v1, v2, 0.0]) / v
    total = np.array([v1 + v13, v2, v13]) / v
    return first, total


def evaluate(fun: Callable[[NDArray[np.float64]], NDArray[np.float64]], design: SaltelliDesign):
    """Evaluate ``fun`` (rows of unit-cube points -> outputs) on a design and split the results."""
    return design.split(fun(design.points()))
