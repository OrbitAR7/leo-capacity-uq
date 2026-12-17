"""The browser demo's data and reference runs agree with this package.

``scripts/export_demo_data.py`` writes ``demo/src/data/model.json`` and the
reference runs ``demo/tests/fixtures/golden.json`` that the demo's own tests
check its solver against. These tests fail when a change to the model, its
constants or the input ranges is not carried over to the demo (rerun the
export script). They need only the committed JSON, not the catalogues.
"""

from __future__ import annotations

import json

import numpy as np
import pytest
from scipy.integrate import solve_ivp

from conftest import REPO
from leo_capacity_uq import atmosphere, constants, priors, projection
from leo_capacity_uq import model as m
from leo_capacity_uq.collisions import N
from leo_capacity_uq.shells import ShellGrid

DEMO = REPO / "demo"


@pytest.fixture(scope="module")
def exported():
    data = json.loads((DEMO / "src" / "data" / "model.json").read_text(encoding="utf-8"))
    golden = json.loads((DEMO / "tests" / "fixtures" / "golden.json").read_text(encoding="utf-8"))
    return data, golden


def _setup(data: dict, rule: str) -> projection.Setup:
    return projection.Setup(
        ShellGrid(data["edges_km"]), np.array(data["x0"]), np.array(data["launch_S"]), np.array(data["launch_D"]),
        constellation_share=np.array(data["constellation_share"]), rule=rule,
        runaway_cap=data["runaway_cap"], years=data["years"],
    )


def test_constants_and_tables_match_the_package(exported):
    data, _ = exported
    assert data["constants"] == {"mu_earth_m3_s2": constants.MU_EARTH_M3_S2, "r_earth_km": constants.R_EARTH_KM,
                                 "seconds_per_year": constants.SECONDS_PER_YEAR}
    assert data["atmosphere"]["nominal_density"] == atmosphere.NOMINAL_DENSITY.tolist()
    assert data["atmosphere"]["scale_height_km"] == atmosphere.SCALE_HEIGHT_KM.tolist()
    assert data["atmosphere"]["base_altitude_km"] == atmosphere.BASE_ALTITUDE_KM.tolist()
    sp = projection.MOCAT3_SPECIES
    assert data["species"]["mass_kg"] == list(sp.mass_kg)
    assert data["species"]["radius_m"] == list(sp.radius_m)
    assert data["species"]["drag_free"] == list(sp.drag_free)
    assert data["bands_km"] == [list(b) for b in projection.BANDS_KM]
    assert data["edges_km"] == ShellGrid.uniform(200.0, 2000.0, 36).edges_km.tolist()


def test_input_ranges_match_priors(exported):
    data, _ = exported
    expected = {i.name: (i.low, i.high, i.scale) for i in priors.PROJECTION_INPUTS + (priors.MOCAT3_DELTA,)}
    assert {i["name"]: (i["low"], i["high"], i["scale"]) for i in data["inputs"]} == expected


def test_drag_draws_lie_in_their_ranges(exported):
    data, _ = exported
    d = data["drag_draws"]
    ranges = {i.name: i for i in priors.PROJECTION_INPUTS}
    prior = np.array(d["ranges"])
    for j, name in enumerate(d["columns"]):
        assert np.all((prior[:, j] >= ranges[name].low) & (prior[:, j] <= ranges[name].high))
    post = np.array(d["posterior"])
    assert post.shape == prior.shape and np.all(post > 0)


@pytest.mark.parametrize("index", [0, 2, 5])
def test_reference_runs_reproduce(exported, index):
    """Rerun a reference case with this package's model and compare with the committed run."""
    data, golden = exported
    case = golden["cases"][index]
    setup = _setup(data, case["rule"])
    mod = m.SourceSinkModel(projection.parameters(setup, case["inputs"]))

    def cap(t, y):
        return np.sum(y) - setup.runaway_cap

    cap.terminal = True
    sol = solve_ivp(mod.rhs, (0.0, setup.years), setup.x0.ravel(), method="Radau", jac=mod.jacobian,
                    t_eval=np.arange(0.0, setup.years + 0.5, 1.0), rtol=1e-8, atol=1e-6, events=cap)
    assert (sol.status == 1) == case["runaway"]
    assert len(sol.t) == len(case["t"])
    frag = sol.y.T.reshape(-1, 3, setup.grid.n)[:, N, :].sum(axis=1)
    np.testing.assert_allclose(frag, case["totals"][2], rtol=1e-5, atol=1e-2)
    out, runaway = projection.run(setup, case["inputs"])
    assert runaway == case["runaway"]
    np.testing.assert_allclose(out, case["study_outputs"], rtol=1e-9)
