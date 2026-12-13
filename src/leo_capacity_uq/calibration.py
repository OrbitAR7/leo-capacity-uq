"""Bayesian calibration of the hindcast inputs to the catalogue's yearly flows.

Data: for each year of the fitting window, three catalogued counts
(:func:`leo_capacity_uq.hindcast.observed_flows`):

- rocket stages that left orbit. Rocket stages are never operated, so they
  measure drag on intact derelicts (B_D and the density);
- debris that left orbit (B_N and the density);
- fragments of small breakups, which the explosion rate stands for (the
  product of the explosion rate and the fragments per explosion).

Payload decays are not fitted. The model holds operating satellites
drag-free for a fixed lifetime, so it cannot place the decay of a satellite
that reenters while operating; they are compared with the posterior instead.

Likelihood: each count is negative binomial with the model's flow as its
mean and one dispersion per series, independent across bins and series.
Flows are used instead of stocks because one breakup raises every later
year's stock, so yearly stocks are far from independent.

- Decays are summed over 5-year bins ending in the last year of the window.
  The model places every object at its mean altitude, so it cannot time the
  decay of fragments from low breakups to the year; a 5-year bin keeps the
  total and the solar-cycle swing and forgives the timing within the bin.
- Small-breakup fragments are fitted yearly from 1991. Their creation dates
  are exact, but the model's explosion rate per derelict is constant, and
  the catalogue's rate fell about threefold after 1990 (the basis of the
  explosion range in :data:`leo_capacity_uq.hindcast.HINDCAST_INPUTS`); the
  projection needs the recent rate.

Priors: every hindcast input uniform on its range, on the value or on its
logarithm (:data:`leo_capacity_uq.hindcast.HINDCAST_INPUTS`); each dispersion
log-uniform on :data:`DISPERSION_RANGE`.

The sampler works on z = logit(u), with u the position of each input in its
range, so that the target is smooth and unbounded. The log prior on z is
sum log(u (1 - u)).
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np
from numpy.typing import NDArray
from scipy.special import expit, gammaln

from . import hindcast as hc
from .model import SimulationError
from .priors import Input
from .shells import ShellGrid

__all__ = [
    "FITTED_SERIES",
    "DISPERSION_RANGE",
    "CALIBRATED_INPUTS",
    "negbin_logpmf",
    "to_values",
    "Posterior",
    "model_series",
]

@dataclass(frozen=True)
class Series:
    """One observed series in the likelihood.

    Attributes
    ----------
    observed : str
        Attribute of :class:`~leo_capacity_uq.hindcast.ObservedFlows`.
    model : str
        Flow from :func:`leo_capacity_uq.hindcast.run`.
    bin_years : int
        Years summed per bin; bins end in the last year of the window.
    start : int
        First year used (a bin starting earlier is dropped).
    """

    observed: str
    model: str
    bin_years: int
    start: int


#: Series that enter the likelihood.
FITTED_SERIES = (
    Series("rocket_decays", "rocket_decays", 5, 1957),
    Series("fragment_decays", "fragment_decays", 5, 1957),
    Series("small_breakup_fragments", "explosion_fragments", 1, 1991),
)

#: Range of the negative-binomial dispersion phi (variance mu + mu^2 / phi).
DISPERSION_RANGE = (0.3, 1000.0)

#: The density's response to solar activity, widened from the prior-predictive range (0.5-1.5).
F107_EXPONENT = Input(
    "f107_exponent", "Exponent k in density factor (F10.7 / mean F10.7)^k", 0.5, 3.0, "lin", "-",
    "Assumed. Widened from 0.5-1.5 after a first fit pressed against 1.5: the yearly mean F10.7 changes by a "
    "factor of about 2.5 over a solar cycle, while the density at the altitudes of decaying objects changes by "
    "roughly an order of magnitude, which needs k near 2-3.")

CALIBRATED_INPUTS: tuple[Input, ...] = tuple(
    F107_EXPONENT if i.name == "f107_exponent" else i for i in hc.HINDCAST_INPUTS
) + tuple(
    Input(f"dispersion_{ser.observed}", f"Negative-binomial dispersion of {ser.observed.replace('_', ' ')}",
          *DISPERSION_RANGE, "log", "-", "Assumed: from nearly Poisson (1000) to a coefficient of variation near "
          "2 (0.3).")
    for ser in FITTED_SERIES
)

#: Floor on the model mean, for years in which the model predicts no flow at all.
MEAN_FLOOR = 0.01


def negbin_logpmf(k: NDArray[np.float64], mu: NDArray[np.float64], phi: float) -> NDArray[np.float64]:
    """log P(k) for a negative binomial with mean mu and dispersion phi (variance mu + mu^2 / phi)."""
    k = np.asarray(k, float)
    mu = np.asarray(mu, float)
    return (gammaln(k + phi) - gammaln(phi) - gammaln(k + 1.0)
            + phi * np.log(phi / (phi + mu)) + k * np.log(mu / (phi + mu)))


def to_values(z: NDArray[np.float64]) -> dict[str, NDArray[np.float64]]:
    """Input values for rows of z = logit(u), shape (n, d) or (d,); arrays keyed by input name."""
    u = expit(np.asarray(z, float))
    return {inp.name: inp.from_unit(u[..., j]) for j, inp in enumerate(CALIBRATED_INPUTS)}


def binned(values: NDArray[np.float64], years: NDArray[np.int_], series: Series, last: int
           ) -> tuple[NDArray[np.float64], NDArray[np.int_]]:
    """Sums of ``values`` over the series' bins up to ``last``, and the last year of each bin."""
    values = np.asarray(values, float)
    ends = np.arange(last, series.start + series.bin_years - 2, -series.bin_years)[::-1]
    sums = np.array([values[(years > e - series.bin_years) & (years <= e)].sum() for e in ends])
    return sums, ends


def model_series(flows: dict[str, NDArray[np.float64]]) -> dict[str, NDArray[np.float64]]:
    """Model counterparts of the observed series, keyed by observed name (including payload decays)."""
    out = {ser.observed: flows[ser.model] for ser in FITTED_SERIES}
    out["payload_decays"] = flows["derelict_decays"] - flows["rocket_decays"] + flows["disposed"]
    return out


@dataclass
class Posterior:
    """Log posterior of the calibrated inputs, as a function of z = logit(u).

    Attributes
    ----------
    sources : HistoricalSources
        Forcing, starting at ``observed.years[0]``.
    observed : ObservedFlows
    grid : ShellGrid
    f107 : dict
    first, last : int
        Fitting window (inclusive).
    rule : str
        Collision outcome rule.
    """

    sources: hc.HistoricalSources
    observed: hc.ObservedFlows
    grid: ShellGrid
    f107: dict
    first: int
    last: int
    rule: str = "breakup_model"

    @property
    def inputs(self) -> tuple[Input, ...]:
        return CALIBRATED_INPUTS

    @property
    def dim(self) -> int:
        return len(self.inputs)

    def values(self, z: NDArray[np.float64]) -> dict[str, float]:
        """Input values at z."""
        return {k: float(v) for k, v in to_values(z).items()}

    def log_prior(self, z: NDArray[np.float64]) -> float:
        z = np.asarray(z, float)
        # log(u (1 - u)) with u = expit(z), written to stay finite for large |z|.
        return float(np.sum(-np.logaddexp(0.0, z) - np.logaddexp(0.0, -z)))

    def simulate(self, v: dict[str, float], until: int | None = None):
        """Hindcast states and flows for input values v (to ``until``, default the end of the window)."""
        return hc.run(self.sources, self.grid, v, self.f107, rule=self.rule, flows=True,
                      until=self.last if until is None else until)

    def log_likelihood_of(self, v: dict[str, float], flows: dict[str, NDArray[np.float64]]) -> float:
        """Sum over the fitted series of the negative-binomial log likelihood of the binned counts."""
        total = 0.0
        for ser in FITTED_SERIES:
            k, mu = self.binned_pair(ser, flows)
            total += float(np.sum(negbin_logpmf(k, np.maximum(mu, MEAN_FLOOR), v[f"dispersion_{ser.observed}"])))
        return total

    def binned_pair(self, ser: Series, flows: dict[str, NDArray[np.float64]], last: int | None = None
                    ) -> tuple[NDArray[np.float64], NDArray[np.float64]]:
        """Observed and model counts of one series, binned, from the series start (or ``first``) to ``last``."""
        last = self.last if last is None else last
        ser = replace(ser, start=max(ser.start, self.first))
        fy = self.sources.years[: len(flows[ser.model])]
        k, _ = binned(getattr(self.observed, ser.observed)[: len(fy)], self.observed.years[: len(fy)], ser, last)
        mu, _ = binned(flows[ser.model], fy, ser, last)
        return k, mu

    def __call__(self, z: NDArray[np.float64]) -> float:
        v = self.values(z)
        try:
            _, flows = self.simulate(v)
        except SimulationError:
            return -np.inf
        ll = self.log_likelihood_of(v, flows)
        return ll + self.log_prior(z) if np.isfinite(ll) else -np.inf
