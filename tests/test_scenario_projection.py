"""Input ranges, present-day state and launch rates, projection outputs, and the hindcast driver."""

from __future__ import annotations

import math

import numpy as np
import pytest

from leo_capacity_uq import catalogue as c
from leo_capacity_uq import hindcast as hc
from leo_capacity_uq import priors, projection, scenario
from leo_capacity_uq.collisions import D, N, S
from leo_capacity_uq.shells import ShellGrid
from test_catalogue import CELESTRAK, GCAT


# ----------------------------------------------------------------- priors

def test_input_mapping():
    lin = priors.Input("a", "a", 2.0, 4.0, "lin", "-", "test")
    log = priors.Input("b", "b", 1e-4, 1e-2, "log", "-", "test")
    np.testing.assert_allclose(lin.from_unit(np.array([0.0, 0.5, 1.0])), [2.0, 3.0, 4.0])
    np.testing.assert_allclose(log.from_unit(np.array([0.0, 0.5, 1.0])), [1e-4, 1e-3, 1e-2])
    assert log.nominal == pytest.approx(1e-3)
    x = priors.to_physical(np.array([[0.0, 1.0]]), (lin, log))
    np.testing.assert_allclose(x, [[2.0, 1e-2]])
    with pytest.raises(ValueError):
        priors.to_physical(np.zeros((1, 3)), (lin, log))


def test_every_input_has_a_valid_range_and_a_basis():
    for inp in priors.PROJECTION_INPUTS + (priors.MOCAT3_DELTA,) + hc.HINDCAST_INPUTS:
        assert inp.low < inp.high and inp.source
        if inp.scale == "log":
            assert inp.low > 0


# --------------------------------------------------------------- scenario

@pytest.fixture
def cats(tmp_path):
    a, b = tmp_path / "satcat.csv", tmp_path / "satcat.tsv"
    a.write_text(CELESTRAK)
    b.write_text(GCAT)
    return c.load_celestrak(a), c.load_gcat(b)


def test_shell_index():
    g = ShellGrid.uniform(200, 400, 2)
    np.testing.assert_array_equal(scenario.shell_index(g, np.array([199.9, 200, 299.9, 300, 399.9, 400, np.nan])),
                                  [-1, 0, 0, 1, 1, -1, -1])


def test_initial_population(cats):
    s, _ = cats
    grid = ShellGrid.uniform(200, 1000, 8)
    b = scenario.initial_population(s, grid, np.datetime64("2000-06-01"))
    # Payload 10 is active at 490 km (shell 2); the rocket body (450 km mean) is derelict;
    # the debris object has apogee 30000 km and is not in LEO; payload 13 orbits the Moon.
    assert b.x[S, 2] == 1 and b.x[D, 2] == 1 and b.x.sum() == 2
    b2 = scenario.initial_population(s, grid, np.datetime64("2002-01-01"))
    assert b2.x.sum() == 1  # rocket body decayed in 2001


def test_recent_launch_rates(cats):
    s, g = cats
    grid = ShellGrid.uniform(200, 1000, 8)
    r = scenario.recent_launch_rates(s, g, grid, 2000, 2001)
    assert r.x[S].sum() == pytest.approx(0.5)  # one LEO payload in two years
    assert r.x[S, 2] == pytest.approx(0.5)
    assert r.x[D, 2] == pytest.approx(0.5)  # stage at (200 + 700) / 2 = 450 km
    assert r.x[N].sum() == 0


def test_constellation_share(cats, tmp_path):
    s, _ = cats
    grid = ShellGrid.uniform(200, 1000, 8)
    assert scenario.constellation_share(s, grid, 2000, 2001).sum() == 0  # payload "A" is not a constellation
    rows = CELESTRAK.splitlines()
    rows += ["STARLINK-1007,2000-003A,20,PAY,+,US,2000-03-01,AFETR,,95,53,495,485,,,EA,ORB",
             "starlink-1008,2000-003B,21,PAY,+,US,2000-03-01,AFETR,,95,53,495,485,,,EA,ORB",
             "ONEWEB-0012,2000-004A,22,PAY,+,UK,2000-04-01,AFETR,,110,88,1210,1190,,,EA,ORB"]
    f = tmp_path / "with_constellations.csv"
    f.write_text("\n".join(rows) + "\n")
    s2 = c.load_celestrak(f)
    assert list(scenario.is_constellation(s2)) == [False, False, False, False, True, True, True]
    share = scenario.constellation_share(s2, grid, 2000, 2001)
    assert share[2] == pytest.approx(2 / 3)  # A and two Starlinks at 485-495 km
    assert share[7] == 0  # OneWeb at 1200 km is outside this grid
    assert np.count_nonzero(share) == 1


def test_projection_disposal_weights_the_two_inputs_by_constellation_share():
    grid = ShellGrid.uniform(200, 400, 4)
    share = np.array([0.0, 0.25, 1.0, 0.5])
    setup = projection.Setup(grid, np.zeros((3, 4)), np.zeros(4), np.zeros(4), constellation_share=share)
    v = dict(NOMINAL, disposal_constellation=0.95, disposal_other=0.55)
    np.testing.assert_allclose(projection.parameters(setup, v).disposal_fraction,
                               [0.55, 0.65, 0.95, 0.75])
    plain = projection.Setup(grid, np.zeros((3, 4)), np.zeros(4), np.zeros(4))
    np.testing.assert_allclose(projection.parameters(plain, v).disposal_fraction, 0.55)


# ------------------------------------------------------------- projection

NOMINAL = {i.name: i.nominal for i in priors.PROJECTION_INPUTS}


def test_projection_outputs_are_consistent():
    grid = ShellGrid.uniform(200, 2000, 36)
    x0 = np.zeros((3, 36))
    x0[N, 10:20] = 100.0
    setup = projection.Setup(grid, x0, np.zeros(36), np.zeros(36), years=50.0)
    out, runaway = projection.run(setup, NOMINAL)
    names = projection.output_names()
    assert len(out) == len(names) and not runaway
    k = names.index("log10N_total_50yr")
    bands = sum(10 ** out[names.index(f"log10N_{int(a)}-{int(b)}km_50yr")] - 1 for a, b in projection.BANDS_KM)
    assert bands == pytest.approx(10 ** out[k] - 1, rel=1e-9)
    assert out[-1] == 50.0  # fragments only decay, so they never double (censored at the run length)


def test_projection_doubling_time_matches_analytic():
    # One shell, no drag, collision radii near zero: fragments come only from
    # explosions of derelicts held at D* by matching launches, so N grows
    # linearly at eps n_x D* and doubles after N0 / (eps n_x D*).
    grid = ShellGrid([1950.0, 2000.0])
    v = dict(NOMINAL, explosion_rate=1e-3, ballistic_D=1e-12, ballistic_N=1e-12, fragment_scale=1.0,
             alpha_active=1e-12, alpha_active_pair=1e-12)
    d_star = 1000.0
    x0 = np.array([[0.0], [d_star], [5000.0]])
    lam_d = np.array([1e-3 * d_star])  # replaces exploded derelicts, keeps D constant
    tiny = projection.MOCAT3_SPECIES.__class__(projection.MOCAT3_SPECIES.mass_kg, (1e-9, 1e-9, 1e-9),
                                                projection.MOCAT3_SPECIES.ballistic_m2_kg)
    setup = projection.Setup(grid, x0, np.zeros(1), lam_d, years=200.0, species=tiny)
    out, _ = projection.run(setup, v)
    rate = 1e-3 * 6.0 * 0.1**-1.6 * d_star
    assert out[-1] == pytest.approx(5000.0 / rate, rel=1e-3)


def test_projection_runaway_flag():
    grid = ShellGrid.uniform(200, 2000, 36)
    x0 = np.zeros((3, 36))
    x0[D, 30], x0[N, 30] = 1000.0, 100.0  # explosions push the total past the cap
    setup = projection.Setup(grid, x0, np.zeros(36), np.zeros(36), years=10.0, runaway_cap=1200.0)
    out, runaway = projection.run(setup, dict(NOMINAL, explosion_rate=1e-3))
    assert runaway


def test_mocat3_rule_uses_delta():
    grid = ShellGrid.uniform(200, 2000, 36)
    setup = projection.Setup(grid, np.zeros((3, 36)), np.zeros(36), np.zeros(36), rule="mocat3")
    p = projection.parameters(setup, dict(NOMINAL, delta=7.0))
    assert p.mocat3_delta == 7.0 and p.collision_rule == "mocat3"
    assert p.density_factor(-1.0) == pytest.approx(NOMINAL["density_scale"] * (1 + NOMINAL["solar_amplitude"]))


# --------------------------------------------------------------- hindcast

def test_yearly_f107(tmp_path):
    p = tmp_path / "sw.csv"
    p.write_text(
        "DATE,F10.7_OBS,F10.7_DATA_TYPE\n"
        "1957-10-01,200.0,OBS\n1957-10-02,100.0,OBS\n1958-01-01,150.0,INT\n1958-01-02,,OBS\n2030-01-01,90.0,PRD\n"
    )
    assert hc.yearly_f107(p) == {1957: 150.0, 1958: 150.0}


def test_historical_sources_and_observed_stocks(cats):
    s, g = cats
    grid = ShellGrid.uniform(200, 1000, 8)
    src = hc.historical_sources(s, g, grid, 2000, 2004, min_event=2)
    assert src.launch_S.sum() == 1 and src.launch_S[0, 2] == 1  # payload 10, current orbit 490 km
    assert src.launch_D.sum() == 1
    # The 2003 pair (2 fragments) meets min_event=2 and is injected; the single
    # battery fragment of 2004 is a small breakup and is not; the fairing is injected.
    assert src.injected_N.sum() == 3 and src.small_breakup_fragments[4] == 1
    assert src.injected_N[3].sum() == 2 and src.injected_N[0].sum() == 1
    intact, debris = hc.observed_stocks(g, grid, np.array([2000, 2004]))
    np.testing.assert_array_equal(intact, [2, 1])
    np.testing.assert_array_equal(debris, [1, 4])


def test_hindcast_run_accumulates_injected_fragments(cats):
    s, g = cats
    grid = ShellGrid.uniform(200, 1000, 8)
    src = hc.historical_sources(s, g, grid, 2000, 2004, min_event=2)
    v = {i.name: i.nominal for i in hc.HINDCAST_INPUTS}
    v.update(ballistic_N=1e-12, ballistic_D=1e-12, explosion_rate=1e-12, alpha_active=1e-12,
             alpha_active_pair=1e-12, fragment_scale=1e-12)
    x = hc.run(src, grid, v, {y: 150.0 for y in range(2000, 2005)})
    np.testing.assert_allclose(x[:, N].sum(axis=1), np.cumsum(src.injected_N.sum(axis=1)), rtol=1e-6)
    assert x.shape == (5, 3, 8)
