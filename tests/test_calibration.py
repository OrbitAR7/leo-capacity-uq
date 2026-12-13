"""Hindcast flows, the likelihood and the calibration pipeline."""

from __future__ import annotations

import numpy as np
import pytest
from scipy.special import expit, logit
from scipy.stats import nbinom, poisson

from leo_capacity_uq import calibration as cal
from leo_capacity_uq import hindcast as hc
from leo_capacity_uq import mcmc
from leo_capacity_uq.breakup import explosion_fragment_count
from leo_capacity_uq.collisions import D, N, S
from leo_capacity_uq.model import SimulationError
from leo_capacity_uq.shells import ShellGrid

GRID = ShellGrid.uniform(200.0, 2000.0, 36)
MID = {i.name: i.nominal for i in cal.CALIBRATED_INPUTS}


def _sources(years=np.arange(1990, 2000), payloads=True, seed=0):
    rng = np.random.default_rng(seed)
    y, k = years.size, GRID.n
    return hc.HistoricalSources(
        years=years,
        launch_S=rng.uniform(0, 20, (y, k)) if payloads else np.zeros((y, k)),
        launch_D=rng.uniform(0, 5, (y, k)),
        injected_N=rng.uniform(0, 50, (y, k)),
        dropped={},
        small_breakup_fragments=np.zeros(y),
    )


F107 = {y: 70.0 + 10.0 * (y % 11) for y in range(1950, 2030)}


# ------------------------------------------------------------ hindcast flows


def test_flows_close_the_count():
    """Objects in orbit at the end = launched + injected - disposed - decayed + net explosion fragments."""
    src = _sources()
    v = dict(MID, explosion_rate=1e-3)
    x, fl = hc.run(src, GRID, v, F107, rule="none", flows=True)
    n_expl = v["fragment_scale"] * explosion_fragment_count(1.0, 0.1)
    explosions = fl["explosion_fragments"] / n_expl
    added = (src.launch_S.sum(1) + src.launch_D.sum(1) + src.injected_N.sum(1) - fl["disposed"]
             - fl["derelict_decays"] - fl["fragment_decays"] + fl["explosion_fragments"] - explosions)
    total = x.reshape(len(src.years), -1).sum(1)
    assert np.allclose(np.cumsum(added), total, rtol=1e-5)
    assert np.all(fl["explosion_fragments"] > 0)


def test_rocket_tracer_matches_derelicts_without_payloads():
    """With no payloads and no collisions, every derelict is a rocket stage."""
    src = _sources(payloads=False)
    v = dict(MID, explosion_rate=1e-3)
    _, fl = hc.run(src, GRID, v, F107, rule="none", flows=True)
    assert np.allclose(fl["rocket_decays"], fl["derelict_decays"], rtol=1e-4, atol=1e-6)
    assert np.all(fl["disposed"] == 0.0)


def test_flows_do_not_change_the_states():
    src = _sources()
    plain = hc.run(src, GRID, MID, F107)
    x, _ = hc.run(src, GRID, MID, F107, flows=True)
    assert np.allclose(plain, x, rtol=1e-4, atol=1e-2)


def test_run_until():
    src = _sources()
    x, fl = hc.run(src, GRID, MID, F107, flows=True, until=1994)
    assert x.shape == (5, 3, GRID.n)
    assert all(v.shape == (5,) for v in fl.values())
    full = hc.run(src, GRID, MID, F107)
    assert np.allclose(x, full[:5], rtol=1e-4, atol=1e-2)


def test_more_drag_more_decays():
    src = _sources()
    _, lo = hc.run(src, GRID, MID, F107, flows=True)
    _, hi = hc.run(src, GRID, dict(MID, density_scale=2 * MID["density_scale"]), F107, flows=True)
    for key in ("rocket_decays", "derelict_decays", "fragment_decays"):
        assert hi[key].sum() > lo[key].sum()


# ---------------------------------------------------------------- likelihood


@pytest.mark.parametrize("mu, phi", [(0.3, 0.5), (12.0, 3.0), (400.0, 50.0)])
def test_negbin_matches_scipy(mu, phi):
    k = np.arange(0, 60)
    assert np.allclose(cal.negbin_logpmf(k, mu, phi), nbinom.logpmf(k, phi, phi / (phi + mu)))


def test_negbin_tends_to_poisson():
    k = np.arange(0, 40)
    assert np.allclose(cal.negbin_logpmf(k, 10.0, 1e7), poisson.logpmf(k, 10.0), atol=1e-4)


def test_bins_end_in_the_last_year():
    years = np.arange(1957, 2026)
    vals = np.arange(years.size, dtype=float)
    ser = cal.Series("x", "x", 5, 1957)
    sums, ends = cal.binned(vals, years, ser, 2010)
    assert ends[-1] == 2010 and ends[0] == 1965 and np.all(np.diff(ends) == 5)  # first bin 1961-1965
    assert sums[-1] == vals[(years >= 2006) & (years <= 2010)].sum()
    yearly = cal.binned(vals, years, cal.Series("x", "x", 1, 1991), 2010)
    assert yearly[1][0] == 1991 and yearly[0].size == 20


def _posterior(src, obs_counts, first=1990, last=1999):
    obs = hc.ObservedFlows(years=src.years, rocket_decays=obs_counts["rocket_decays"],
                           payload_decays=np.zeros(src.years.size), fragment_decays=obs_counts["fragment_decays"],
                           small_breakup_fragments=obs_counts["small_breakup_fragments"])
    return cal.Posterior(src, obs, GRID, F107, first, last)


def test_posterior_prior_and_values():
    src = _sources()
    zeros = {k: np.zeros(src.years.size) for k in ("rocket_decays", "fragment_decays", "small_breakup_fragments")}
    post = _posterior(src, zeros)
    z = np.linspace(-3, 3, post.dim)
    u = expit(z)
    assert post.log_prior(z) == pytest.approx(np.sum(np.log(u * (1 - u))))
    assert post.log_prior(np.full(post.dim, 800.0)) > -np.inf  # stays finite far out
    v = post.values(np.zeros(post.dim))
    for inp in post.inputs:
        assert v[inp.name] == pytest.approx(inp.nominal)


def test_posterior_is_highest_near_the_truth():
    """Data generated by the model itself: the log likelihood falls away from the generating inputs."""
    src = _sources(years=np.arange(1971, 2011))
    zeros = {k: np.zeros(src.years.size) for k in ("rocket_decays", "fragment_decays", "small_breakup_fragments")}
    post = _posterior(src, zeros, 1971, 2010)
    truth = dict(MID, dispersion_rocket_decays=100.0, dispersion_fragment_decays=100.0,
                 dispersion_small_breakup_fragments=100.0)
    _, fl = post.simulate(truth)
    counts = {ser.observed: np.round(fl[ser.model]) for ser in cal.FITTED_SERIES}
    post = _posterior(src, counts, 1971, 2010)
    best = post.log_likelihood_of(truth, fl)
    for name, factor in (("density_scale", 1.5), ("ballistic_N", 0.6), ("explosion_rate", 1.8)):
        v = dict(truth, **{name: truth[name] * factor})
        _, f2 = post.simulate(v)
        assert post.log_likelihood_of(v, f2) < best - 1.0, name


def test_failed_run_gives_minus_infinity(monkeypatch):
    src = _sources()
    post = _posterior(src, {k: np.zeros(src.years.size)
                            for k in ("rocket_decays", "fragment_decays", "small_breakup_fragments")})

    def fail(*a, **k):
        raise SimulationError("test")

    monkeypatch.setattr(hc, "run", fail)
    assert post(np.zeros(post.dim)) == -np.inf


@pytest.mark.slow
def test_interval_coverage_on_a_toy_decay_model():
    """DRAM with the negative-binomial likelihood: 90% intervals cover the truth about 90% of the time.

    Counts k_t ~ NB(a exp(-b t), phi) for t = 0..19, with a, b and phi unknown; flat priors on log a,
    b and log phi. 60 synthetic data sets.
    """
    t = np.arange(20.0)
    rng = np.random.default_rng(11)
    truth = np.array([np.log(200.0), 0.1, np.log(20.0)])
    hits = np.zeros(3)
    reps = 60
    for _ in range(reps):
        mu = np.exp(truth[0] - truth[1] * t)
        phi = np.exp(truth[2])
        k = rng.negative_binomial(phi, phi / (phi + mu))

        def logp(x):
            if not (0.0 < x[1] < 1.0 and -2.0 < x[2] < 8.0):
                return -np.inf
            return float(np.sum(cal.negbin_logpmf(k, np.exp(x[0] - x[1] * t), np.exp(x[2]))))

        r = mcmc.dram(logp, truth + 0.05, 4000, 1e-3 * np.eye(3), rng)
        lo, hi = np.percentile(r.samples[1000:], [5, 95], axis=0)
        hits += (lo <= truth) & (truth <= hi)
    cover = hits / reps
    # Binomial(60, 0.9): 0.78-0.98 holds with probability above 99%.
    assert np.all((cover >= 0.78) & (cover <= 0.98)), cover


# ------------------------------------------------------- downloaded data


@pytest.fixture(scope="module")
def real():
    from leo_capacity_uq import catalogue as c
    from leo_capacity_uq import data

    try:
        s = c.load_celestrak(data.verify("celestrak_satcat.csv"))
        g = c.load_gcat(data.verify("gcat_satcat.tsv"))
    except FileNotFoundError:
        pytest.skip("catalogue files not downloaded")
    return s, g


def test_short_lived_objects_leave_forcing_and_flows_together(real):
    s, g = real
    all_src = hc.historical_sources(s, g, GRID, 1957, 2025)
    src = hc.historical_sources(s, g, GRID, 1957, 2025, min_life_yr=1.0)
    obs0 = hc.observed_flows(s, g, GRID, 1957, 2025)
    obs = hc.observed_flows(s, g, GRID, 1957, 2025, min_life_yr=1.0)
    for key in ("launch_S", "launch_D", "injected_N"):
        assert getattr(src, key).sum() < getattr(all_src, key).sum()
    # Decays drop by exactly the short-lived objects dropped from the forcing.
    dropped_rockets = all_src.launch_D.sum() - src.launch_D.sum()
    assert obs0.rocket_decays.sum() - obs.rocket_decays.sum() == pytest.approx(dropped_rockets, abs=60)
    # Every forced object that decayed is counted once: decays never exceed what was put in.
    assert obs.rocket_decays.sum() <= src.launch_D.sum()
    assert obs.payload_decays.sum() <= src.launch_S.sum()
    assert np.array_equal(obs.small_breakup_fragments, obs0.small_breakup_fragments)
    assert obs.small_breakup_fragments.sum() <= all_src.small_breakup_fragments.sum()


def test_prior_hindcast_sources_unchanged(real):
    """The default selection is the one the prior-predictive hindcast was run with (its results file)."""
    s, g = real
    src = hc.historical_sources(s, g, GRID, 1957, 2025, min_event=50)
    assert src.launch_S.sum() == 22447 and src.launch_D.sum() == 3483 and src.injected_N.sum() == 28025
    assert src.small_breakup_fragments.sum() == 2414
    assert src.dropped == {"S": 217, "D": 846, "N": 681}
    assert logit(0.5) == 0.0
