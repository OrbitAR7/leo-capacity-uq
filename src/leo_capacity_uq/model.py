"""Multi-shell, three-species source-sink model of the LEO population.

Units: time in years, altitude in km, counts in objects, rates in objects per
year. Mass in kg, radius in m, ballistic coefficient B = C_D A / m in m^2/kg.

State
-----
``x`` has shape (3, K): rows are active satellites S, derelict intact objects
D and tracked fragments N; columns are shells, lowest first. Flattened states
are ``x.ravel()``, so the index of species s in shell k is s*K + k.

Rate equations (all terms per shell k; full statement and dimension checks in
``docs/models.md``):

- launches lambda_S(t), lambda_D(t) into S and D, plus optional external
  sources (for example dated fragmentation events);
- end of operational life after tau_op: S leaves at S/tau_op; a fraction P_M
  (one value, or one per shell) is disposed of (removed) and the rest becomes D;
- drag: species s leaves shell k at rate d_sk x_sk and enters shell k-1, with
  d_sk = |da/dt| / width_k and da/dt = -rho(h_k) f(t) B_s sqrt(mu (R + h_k));
  objects leaving the lowest shell are removed. Active satellites can be
  marked drag-free (station-keeping);
- explosions of D at rate eps per object, each creating 6 S Lc^-1.6 fragments;
- collisions: reactions from :mod:`leo_capacity_uq.collisions`.

The model also accumulates six running totals ("tally"), so that the total
count obeys an exact identity used as a test:

    sum x(t) - sum x(0) = launched + external + top_inflow
                          - disposed - decayed + fragmentation_net
"""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from typing import Literal

import numpy as np
from numpy.typing import ArrayLike, NDArray
from scipy.integrate import solve_ivp

from .atmosphere import exponential_density
from .breakup import explosion_fragment_count
from .collisions import (
    D,
    N,
    S,
    Reaction,
    breakup_model_reactions,
    collision_rate_coefficient,
    mocat3_reactions,
)
from .constants import KM_PER_M, MU_EARTH_M3_S2, R_EARTH_KM, SECONDS_PER_YEAR
from .shells import ShellGrid

__all__ = [
    "TALLY_NAMES",
    "Species",
    "ModelParameters",
    "SourceSinkModel",
    "Trajectory",
    "SimulationError",
    "simulate",
    "equilibrium",
    "stability_eigenvalues",
]

TALLY_NAMES = ("launched", "external", "top_inflow", "disposed", "decayed", "fragmentation_net")

Rates = Callable[[float], NDArray[np.float64]]


class SimulationError(RuntimeError):
    """Raised when integration or an equilibrium solve fails."""


@dataclass(frozen=True)
class Species:
    """Mean physical properties of the three species, in the order (S, D, N).

    Attributes
    ----------
    mass_kg : tuple of float
        Mean mass [kg].
    radius_m : tuple of float
        Mean collision radius [m].
    ballistic_m2_kg : tuple of float
        B = C_D A / m [m^2/kg].
    drag_free : tuple of bool
        Species that do not decay (active satellites holding their orbit).
    """

    mass_kg: tuple[float, float, float]
    radius_m: tuple[float, float, float]
    ballistic_m2_kg: tuple[float, float, float]
    drag_free: tuple[bool, bool, bool] = (True, False, False)


@dataclass(frozen=True)
class ModelParameters:
    """Inputs of :class:`SourceSinkModel`.

    Attributes
    ----------
    shells : ShellGrid
        Altitude shells.
    species : Species
        Physical properties of S, D, N.
    launch_S, launch_D : array of shape (K,) or callable t -> (K,)
        Launch rates into S and D [objects/yr]. Default zero.
    external : callable t -> (3, K), optional
        Additional sources [objects/yr], e.g. dated fragmentation events.
    lifetime_yr : float
        Operational lifetime tau_op [yr].
    disposal_fraction : float, array of shape (K,) or callable t -> float or (K,)
        P_M, fraction of satellites removed at end of life, for all shells or
        per shell.
    v_rel_km_s : float
        Mean relative collision speed [km/s].
    alpha_active_pair, alpha_active : float
        Fraction of S-S and of S-(D or N) collisions not avoided.
    explosion_rate_per_yr : float
        Explosion probability per derelict per year.
    explosion_scale : float
        Breakup-model scaling factor S for explosions.
    min_fragment_length_m : float
        Smallest fragment counted [m].
    fragment_scale : float
        Multiplier on every breakup-model fragment count, for collisions and
        explosions. Default 1.
    collision_rule : {"breakup_model", "mocat3", "none"}
        Collision outcome rule (see :mod:`leo_capacity_uq.collisions`).
    mocat3_delta : float
        Disabling-to-lethal ratio, used only by the "mocat3" rule.
    fragment_collisions : bool
        Include N-N collisions in the "breakup_model" rule.
    drag : bool
        Switch drag on or off.
    density_factor : callable t -> float, optional
        Multiplier on the exponential-model density (solar activity). Default 1.
    top_shell_mirror : bool
        If True, the top shell receives a drag inflow as if the shell above it
        held the same population as the top shell, decaying at the rate of
        that virtual shell (centre one width higher). This is our reading of
        MOCAT-3's boundary condition "D_{h+1} = D_h, N_{h+1} = N_h"
        (D'Ambrosio et al. 2022, Section 4, with Eq. 13). Default False: no
        inflow from above the grid.
    """

    shells: ShellGrid
    species: Species
    launch_S: ArrayLike | Rates | None = None
    launch_D: ArrayLike | Rates | None = None
    external: Rates | None = None
    lifetime_yr: float = 5.0
    disposal_fraction: float | ArrayLike | Callable[[float], float | NDArray[np.float64]] = 0.95
    v_rel_km_s: float = 10.0
    alpha_active_pair: float = 0.01
    alpha_active: float = 0.2
    explosion_rate_per_yr: float = 0.0
    explosion_scale: float = 1.0
    min_fragment_length_m: float = 0.1
    fragment_scale: float = 1.0
    collision_rule: Literal["breakup_model", "mocat3", "none"] = "breakup_model"
    mocat3_delta: float = 10.0
    fragment_collisions: bool = True
    drag: bool = True
    density_factor: Callable[[float], float] | None = None
    top_shell_mirror: bool = False


def _as_rates(value: ArrayLike | Rates | None, k: int, name: str) -> Rates:
    if value is None:
        zero = np.zeros(k)
        return lambda t: zero
    if callable(value):
        return value
    arr = np.asarray(value, dtype=float)
    if arr.shape == ():
        arr = np.full(k, float(arr))
    if arr.shape != (k,):
        raise ValueError(f"{name} must have shape ({k},), got {arr.shape}")
    return lambda t: arr


def _decay_speed_km_yr(altitude_km: ArrayLike) -> NDArray[np.float64]:
    """|da/dt| per unit ballistic coefficient [km/yr per (m^2/kg)].

    da/dt = -rho B sqrt(mu a) for a circular orbit (derivation in docs/models.md),
    with rho from the exponential model and a = R_E + h.
    """
    h = np.asarray(altitude_km, dtype=float)
    a_m = (R_EARTH_KM + h) / KM_PER_M
    return exponential_density(h) * np.sqrt(MU_EARTH_M3_S2 * a_m) * SECONDS_PER_YEAR * KM_PER_M


class SourceSinkModel:
    """Right-hand side, Jacobian and running totals of the rate equations.

    Parameters
    ----------
    params : ModelParameters
    """

    def __init__(self, params: ModelParameters):
        p = params
        if p.lifetime_yr <= 0:
            raise ValueError("lifetime_yr must be positive")
        if not callable(p.disposal_fraction):
            pm = np.asarray(p.disposal_fraction, dtype=float)
            if pm.ndim not in (0, 1) or (pm.ndim == 1 and pm.shape != (p.shells.n,)):
                raise ValueError(f"disposal_fraction must be a number or have shape ({p.shells.n},)")
            if not np.all((pm >= 0.0) & (pm <= 1.0)):
                raise ValueError("disposal_fraction must be in [0, 1]")
        self.params = p
        self.shells = p.shells
        self.K = K = p.shells.n
        self.n_state = 3 * K
        sp = p.species
        self._launch_S = _as_rates(p.launch_S, K, "launch_S")
        self._launch_D = _as_rates(p.launch_D, K, "launch_D")

        # Drag rate coefficients at unit density factor [1/yr], shape (3, K).
        B = np.asarray(sp.ballistic_m2_kg, dtype=float)
        free = np.asarray(sp.drag_free, dtype=bool)
        w = p.shells.widths_km
        base = B[:, None] * _decay_speed_km_yr(p.shells.centers_km)[None, :] / w[None, :]
        base[free] = 0.0
        self._drag_base = base if p.drag else np.zeros_like(base)
        # Inflow coefficient of the top shell under top_shell_mirror [1/yr], shape (3,).
        top = B * _decay_speed_km_yr(p.shells.centers_km[-1] + w[-1]) / w[-1]
        top[free] = 0.0
        self._mirror_base = top if (p.drag and p.top_shell_mirror) else np.zeros(3)

        # Explosions.
        self._n_explosion = p.fragment_scale * explosion_fragment_count(p.explosion_scale, p.min_fragment_length_m)

        # Collisions.
        if p.collision_rule == "breakup_model":
            reactions = breakup_model_reactions(
                sp.mass_kg, p.v_rel_km_s, p.alpha_active_pair, p.alpha_active,
                p.min_fragment_length_m, p.fragment_collisions, fragment_scale=p.fragment_scale,
            )
        elif p.collision_rule == "mocat3":
            reactions = mocat3_reactions(
                sp.mass_kg, p.v_rel_km_s, p.alpha_active_pair, p.alpha_active,
                p.mocat3_delta, p.min_fragment_length_m, fragment_scale=p.fragment_scale,
            )
        elif p.collision_rule == "none":
            reactions = []
        else:
            raise ValueError(f"unknown collision_rule {p.collision_rule!r}")
        self.reactions: list[Reaction] = reactions
        r = np.asarray(sp.radius_m, dtype=float)
        V = p.shells.volumes_km3
        if reactions:
            self._ri = np.array([rx.i for rx in reactions])
            self._rj = np.array([rx.j for rx in reactions])
            self._kappa = np.array([
                rx.multiplier * collision_rate_coefficient(r[rx.i], r[rx.j], p.v_rel_km_s, V)
                for rx in reactions
            ])  # (R, K), 1/yr
            self._change = np.array([rx.change for rx in reactions])  # (R, 3)
        else:
            self._ri = self._rj = np.zeros(0, dtype=int)
            self._kappa = np.zeros((0, K))
            self._change = np.zeros((0, 3))
        self._net_change = self._change.sum(axis=1)  # (R,)

    # ------------------------------------------------------------------ pieces

    def drag_rates(self, t: float) -> NDArray[np.float64]:
        """Drag removal rate coefficient d_sk [1/yr], shape (3, K)."""
        f = self.params.density_factor
        return self._drag_base if f is None else self._drag_base * float(f(t))

    def disposal(self, t: float) -> float | NDArray[np.float64]:
        """Disposal fraction P_M at time t (a number, or one value per shell)."""
        d = self.params.disposal_fraction
        if callable(d):
            d = np.asarray(d(t), dtype=float)
        else:
            d = np.asarray(d, dtype=float)
        return float(d) if d.ndim == 0 else d

    def top_inflow_rates(self, t: float) -> NDArray[np.float64]:
        """Coefficient of the drag inflow into the top shell [1/yr], shape (3,).

        Zero unless ``top_shell_mirror`` is set.
        """
        f = self.params.density_factor
        return self._mirror_base if f is None else self._mirror_base * float(f(t))

    def launches(self, t: float) -> NDArray[np.float64]:
        """Launch rates [objects/yr], shape (3, K) (no launches into N)."""
        out = np.zeros((3, self.K))
        out[S] = self._launch_S(t)
        out[D] = self._launch_D(t)
        return out

    def collision_rates(self, x: NDArray[np.float64]) -> NDArray[np.float64]:
        """Collision rate of each reaction in each shell [collisions/yr], shape (R, K)."""
        return self._kappa * x[self._ri] * x[self._rj]

    def collision_rate_coefficients(self) -> NDArray[np.float64]:
        """multiplier * phi_ij for each reaction and shell [1/yr], shape (R, K)."""
        return self._kappa.copy()

    def explosion_fragments(self) -> float:
        """Fragments created per explosion."""
        return self._n_explosion

    def _external(self, t: float) -> NDArray[np.float64] | None:
        if self.params.external is None:
            return None
        e = np.asarray(self.params.external(t), dtype=float)
        if e.shape != (3, self.K):
            raise ValueError(f"external sources must have shape (3, {self.K})")
        return e

    # --------------------------------------------------------------- equations

    def rhs(self, t: float, y: ArrayLike) -> NDArray[np.float64]:
        """dx/dt for a flattened state of length 3K [objects/yr]."""
        x = np.asarray(y, dtype=float).reshape(3, self.K)
        p = self.params
        f = self.launches(t)
        ext = self._external(t)
        if ext is not None:
            f += ext
        eol = x[S] / p.lifetime_yr
        f[S] -= eol
        f[D] += (1.0 - self.disposal(t)) * eol
        out = self.drag_rates(t) * x
        f -= out
        f[:, :-1] += out[:, 1:]
        f[:, -1] += self.top_inflow_rates(t) * x[:, -1]
        if p.explosion_rate_per_yr:
            ex = p.explosion_rate_per_yr * x[D]
            f[D] -= ex
            f[N] += self._n_explosion * ex
        if self.reactions:
            c = self.collision_rates(x)  # (R, K)
            f += self._change.T @ c
        return f.ravel()

    def jacobian(self, t: float, y: ArrayLike) -> NDArray[np.float64]:
        """Analytic Jacobian d(rhs)/dx, shape (3K, 3K)."""
        K = self.K
        x = np.asarray(y, dtype=float).reshape(3, K)
        p = self.params
        J = np.zeros((3 * K, 3 * K))
        k = np.arange(K)

        def idx(s: int) -> NDArray[np.int_]:
            return s * K + k

        J[idx(S), idx(S)] -= 1.0 / p.lifetime_yr
        J[idx(D), idx(S)] += (1.0 - self.disposal(t)) / p.lifetime_yr
        d = self.drag_rates(t)
        for s in range(3):
            J[idx(s), idx(s)] -= d[s]
            J[idx(s)[:-1], idx(s)[1:]] += d[s, 1:]
            J[s * K + K - 1, s * K + K - 1] += self.top_inflow_rates(t)[s]
        if p.explosion_rate_per_yr:
            J[idx(D), idx(D)] -= p.explosion_rate_per_yr
            J[idx(N), idx(D)] += self._n_explosion * p.explosion_rate_per_yr
        for r in range(len(self.reactions)):
            i, j, kap = self._ri[r], self._rj[r], self._kappa[r]
            dci = kap * x[j]  # dC/dx_i
            dcj = kap * x[i]  # dC/dx_j
            for s in range(3):
                c = self._change[r, s]
                if c == 0.0:
                    continue
                J[idx(s), idx(i)] += c * dci
                J[idx(s), idx(j)] += c * dcj
        return J

    def tally_rates(self, t: float, y: ArrayLike) -> NDArray[np.float64]:
        """Rates of the six running totals in :data:`TALLY_NAMES` [objects/yr]."""
        x = np.asarray(y, dtype=float).reshape(3, self.K)
        p = self.params
        ext = self._external(t)
        out = self.drag_rates(t) * x
        frag = 0.0
        if p.explosion_rate_per_yr:
            frag += (self._n_explosion - 1.0) * p.explosion_rate_per_yr * x[D].sum()
        if self.reactions:
            frag += float(self._net_change @ self.collision_rates(x).sum(axis=1))
        return np.array([
            self.launches(t).sum(),
            0.0 if ext is None else ext.sum(),
            float(self.top_inflow_rates(t) @ x[:, -1]),
            float(np.sum(self.disposal(t) * x[S])) / p.lifetime_yr,
            out[:, 0].sum(),
            frag,
        ])

    def tally_gradient(self, t: float, y: ArrayLike) -> NDArray[np.float64]:
        """d(tally_rates)/dx, shape (6, 3K)."""
        K = self.K
        x = np.asarray(y, dtype=float).reshape(3, K)
        p = self.params
        G = np.zeros((6, 3 * K))
        d = self.drag_rates(t)
        G[2, [s * K + K - 1 for s in range(3)]] = self.top_inflow_rates(t)
        G[3, S * K : S * K + K] = self.disposal(t) / p.lifetime_yr
        G[4, [s * K for s in range(3)]] = d[:, 0]
        if p.explosion_rate_per_yr:
            G[5, D * K : D * K + K] += (self._n_explosion - 1.0) * p.explosion_rate_per_yr
        for r in range(len(self.reactions)):
            i, j, kap = self._ri[r], self._rj[r], self._kappa[r]
            G[5, i * K : i * K + K] += self._net_change[r] * kap * x[j]
            G[5, j * K : j * K + K] += self._net_change[r] * kap * x[i]
        return G


@dataclass
class Trajectory:
    """Solution of :func:`simulate`.

    Attributes
    ----------
    t : ndarray, shape (n_t,)
        Times [yr].
    x : ndarray, shape (n_t, 3, K)
        Species counts per shell.
    tally : ndarray, shape (n_t, 6) or None
        Running totals in the order of :data:`TALLY_NAMES`.
    n_rhs : int
        Number of right-hand-side evaluations.
    """

    t: NDArray[np.float64]
    x: NDArray[np.float64]
    tally: NDArray[np.float64] | None
    n_rhs: int


def simulate(
    model: SourceSinkModel,
    x0: ArrayLike,
    t_span: tuple[float, float],
    t_eval: ArrayLike | None = None,
    *,
    method: str = "Radau",
    rtol: float = 1e-8,
    atol: float = 1e-6,
    tally: bool = False,
    max_step: float = np.inf,
) -> Trajectory:
    """Integrate the rate equations.

    Implicit methods ("Radau", "BDF", "LSODA") receive the analytic Jacobian.

    Parameters
    ----------
    model : SourceSinkModel
    x0 : array_like, shape (3, K) or (3K,)
        Initial counts.
    t_span : (float, float)
        Start and end time [yr].
    t_eval : array_like, optional
        Output times [yr]; default: the solver's own steps.
    method, rtol, atol, max_step
        Passed to :func:`scipy.integrate.solve_ivp`. ``atol`` is in objects.
    tally : bool
        Also integrate the running totals (initially zero).

    Raises
    ------
    SimulationError
        If the solver reports failure.
    """
    y0 = np.asarray(x0, dtype=float).ravel()
    if y0.size != model.n_state:
        raise ValueError(f"x0 must have {model.n_state} entries")
    n = model.n_state
    if tally:
        y0 = np.concatenate([y0, np.zeros(6)])

        def fun(t, y):
            return np.concatenate([model.rhs(t, y[:n]), model.tally_rates(t, y[:n])])

        def jac(t, y):
            J = np.zeros((n + 6, n + 6))
            J[:n, :n] = model.jacobian(t, y[:n])
            J[n:, :n] = model.tally_gradient(t, y[:n])
            return J
    else:
        fun, jac = model.rhs, model.jacobian
    implicit = method in ("Radau", "BDF", "LSODA")
    sol = solve_ivp(
        fun, t_span, y0, method=method, t_eval=t_eval, rtol=rtol, atol=atol,
        max_step=max_step, **({"jac": jac} if implicit else {}),
    )
    if not sol.success:
        raise SimulationError(f"integration failed: {sol.message}")
    xs = sol.y[:n].T.reshape(-1, 3, model.K)
    tal = sol.y[n:].T if tally else None
    return Trajectory(t=sol.t, x=xs, tally=tal, n_rhs=sol.nfev)


def equilibrium(
    model: SourceSinkModel,
    x_guess: ArrayLike,
    t: float = 0.0,
    *,
    xtol: float = 1e-13,
    ftol: float = 1e-12,
    max_iter: int = 200,
) -> NDArray[np.float64]:
    """Solve rhs(t, x) = 0 by Newton's method with the analytic Jacobian.

    Each step is halved until the residual norm decreases (backtracking). The
    iteration stops when the step is below ``xtol`` relative to the state
    norm, or when the residual is below ``ftol`` relative to the size of the
    individual rate terms, ||launches|| + || |J| |x| ||, which bounds them. The
    second test accepts a state that is already an equilibrium to rounding.
    Which equilibrium is found depends on ``x_guess``; a quadratic system has
    several.

    Returns the equilibrium with shape (3, K).

    Raises
    ------
    SimulationError
        If the Jacobian is singular, the residual cannot be reduced, or
        ``max_iter`` is reached.
    """
    x = np.asarray(x_guess, dtype=float).ravel().copy()
    f = model.rhs(t, x)
    gross = np.linalg.norm(model.launches(t)) + (
        0.0 if model.params.external is None else np.linalg.norm(model._external(t))
    )
    for _ in range(max_iter):
        J = model.jacobian(t, x)
        if np.linalg.norm(f) <= ftol * (gross + np.linalg.norm(np.abs(J) @ np.abs(x))):
            return x.reshape(3, model.K)
        try:
            step = np.linalg.solve(J, -f)
        except np.linalg.LinAlgError as exc:
            raise SimulationError(f"equilibrium solve failed: singular Jacobian ({exc})") from exc
        norm_f = np.linalg.norm(f)
        lam = 1.0
        for _ in range(60):
            x_new = x + lam * step
            f_new = model.rhs(t, x_new)
            if np.linalg.norm(f_new) < norm_f or lam * np.linalg.norm(step) <= xtol * (np.linalg.norm(x) + xtol):
                break
            lam *= 0.5
        else:
            raise SimulationError("equilibrium solve failed: residual could not be reduced")
        x, f = x_new, f_new
        if lam * np.linalg.norm(step) <= xtol * (np.linalg.norm(x) + xtol):
            return x.reshape(3, model.K)
    raise SimulationError(f"equilibrium solve failed: no convergence in {max_iter} iterations")


def stability_eigenvalues(model: SourceSinkModel, x: ArrayLike, t: float = 0.0) -> NDArray[np.complex128]:
    """Eigenvalues of the Jacobian at ``x`` [1/yr], sorted by decreasing real part.

    An equilibrium is linearly stable when every real part is negative.
    """
    ev = np.linalg.eigvals(model.jacobian(t, np.asarray(x, dtype=float).ravel()))
    return ev[np.argsort(-ev.real)]
