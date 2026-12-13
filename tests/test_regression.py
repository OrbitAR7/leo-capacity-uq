"""Rerunning the model reproduces the committed result tables.

Each test recomputes part of a table in ``results/`` from the code and
compares it with the committed file, so a change to the model, the data
pipeline or the integrator settings that would move a reported number fails
here. Tests that need the downloaded catalogues skip without them; the
hindcast rerun is marked slow.

The Sobol' studies themselves take an hour and are not rerun. They are pinned
through their inputs: the projection at mid-range inputs (against
``rule_comparison.md``) and the estimators (``test_sensitivity.py``).
"""

from __future__ import annotations

import csv

import numpy as np
import pytest

from conftest import REPO, load_script, md_table, number
from leo_capacity_uq import catalogue as c
from leo_capacity_uq import data, priors, projection

RESULTS = REPO / "results"


@pytest.fixture(scope="module")
def real():
    try:
        s = c.load_celestrak(data.verify("celestrak_satcat.csv"))
        g = c.load_gcat(data.verify("gcat_satcat.tsv"))
        data.verify("SW-All.csv")
    except FileNotFoundError:
        pytest.skip("data files not downloaded")
    return s, g


def _read_csv(name: str) -> list[dict[str, str]]:
    with open(RESULTS / name, newline="") as fh:
        return list(csv.DictReader(fh))


# ------------------------------------------------------------ no data needed


@pytest.fixture(scope="module")
def mocat3():
    return load_script("compare_mocat3")


@pytest.mark.parametrize("chi", [pytest.param("1%", marks=pytest.mark.slow), "7%",
                                 pytest.param("20%", marks=pytest.mark.slow)])
def test_mocat3_capacity(mocat3, chi):
    row = {r[0]: r for r in md_table(RESULTS / "mocat3_comparison.md", "chi_bar")}[chi]
    r = mocat3.capacity(0.5, "mocat3", number(chi) / 100)
    assert mocat3.fmt(r["x"][0].sum()) == row[1]
    assert mocat3.fmt(r["x"][2].sum()) == row[4]
    assert mocat3.fmt(r["lam"].sum()) == row[7]


# ------------------------------------------------------- downloaded catalogues


def test_catalogue_yearly_stocks(real):
    _, g = real
    rows = _read_csv("catalogue_yearly.csv")
    years = np.array([int(r["year"]) for r in rows])
    ends = np.array([f"{y}-12-31" for y in years], dtype="datetime64[D]")
    leo = c.leo_mask(g)
    for name, kinds in (("payload", ["P"]), ("rocket", ["R"]), ("debris", ["C", "D"])):
        mask = leo & np.isin(g.kind, kinds)
        assert np.array_equal(c.on_orbit_counts(g, ends, mask), [int(r[f"stock_{name}"]) for r in rows]), name
        assert np.array_equal(c.on_orbit_counts(g, ends, mask, by_launch=True),
                              [int(r[f"stock_{name}_by_launch_date"]) for r in rows]), name
        created, ended = c.yearly_flows(g, years, mask)
        assert np.array_equal(created, [int(r[f"created_{name}"]) for r in rows]), name
        assert np.array_equal(ended, [int(r[f"ended_{name}"]) for r in rows]), name


@pytest.mark.parametrize("rule", ["breakup_model", "mocat3"])
def test_projection_at_mid_range(real, rule):
    """The mid-range columns of rule_comparison.md, which use the same setup as the Sobol' studies."""
    sobol = load_script("sobol_projection")
    setup = sobol.build_setup(rule)[0]
    v = {i.name: i.nominal for i in priors.PROJECTION_INPUTS}
    out, runaway = projection.run(setup, v)
    assert not runaway
    got = dict(zip(projection.output_names(), out))
    column = 1 if rule == "breakup_model" else 2
    rows = md_table(RESULTS / "rule_comparison.md", "Output | Mid-range")
    checked = 0
    for r in rows:
        name = r[0]
        if name.startswith("N_"):
            n = 10.0 ** got["log10" + name] - 1.0
            assert abs(n - number(r[column])) <= 0.5 + 1e-4 * n, name
            checked += 1
        elif name.startswith("doubling time"):
            assert round(got["doubling_time_yr"]) == number(r[column])
            checked += 1
    assert checked == len(projection.output_names())


@pytest.mark.slow
def test_hindcast_prior_band(real):
    """All 256 draws of the prior-predictive hindcast, against hindcast_prior.csv (rounded to 0.1)."""
    script = load_script("hindcast_prior")
    from scipy.stats import qmc

    from leo_capacity_uq import hindcast
    from leo_capacity_uq.shells import ShellGrid

    s, g = real
    grid = ShellGrid.uniform(200.0, 2000.0, 36)
    src = hindcast.historical_sources(s, g, grid, script.FIRST, script.LAST, min_event=script.MIN_EVENT)
    f107 = hindcast.yearly_f107(data.verify("SW-All.csv"))
    u = qmc.Sobol(len(hindcast.HINDCAST_INPUTS), scramble=True, seed=script.SEED).random(256)
    script._init((src, grid, f107, "breakup_model"))
    ens = np.array([script._one(row) for row in u])  # (M, Y, 2)
    q = np.percentile(ens, [5, 50, 95], axis=0)
    rows = _read_csv("hindcast_prior.csv")
    for i, r in enumerate(rows):
        for j, kind in enumerate(("intact", "debris")):
            for k, p in enumerate(("p05", "p50", "p95")):
                want = float(r[f"model_{kind}_{p}"])
                assert abs(q[k, i, j] - want) <= 0.05 + 1e-6 * want, (r["year"], kind, p)
