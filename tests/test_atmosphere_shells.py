"""Exponential atmosphere table and shell geometry."""

from __future__ import annotations

import math

import numpy as np
import pytest

from leo_capacity_uq import atmosphere as atm
from leo_capacity_uq.constants import R_EARTH_KM
from leo_capacity_uq.shells import ShellGrid


def test_density_at_layer_bases_equals_table():
    np.testing.assert_allclose(atm.exponential_density(atm.BASE_ALTITUDE_KM), atm.NOMINAL_DENSITY, rtol=1e-15)


def test_density_within_layer_by_hand():
    # 525 km lies in the 500 km layer: 6.967e-13 exp(-25/63.822).
    assert atm.exponential_density(525.0) == pytest.approx(6.967e-13 * math.exp(-25 / 63.822), rel=1e-14)
    # Above 1000 km the last layer continues.
    assert atm.exponential_density(1500.0) == pytest.approx(3.019e-15 * math.exp(-500 / 268.0), rel=1e-14)


def test_density_decreases_with_altitude_in_leo():
    h = np.linspace(150, 2000, 2000)
    assert np.all(np.diff(atm.exponential_density(h)) < 0)


def test_table_shapes_and_negative_altitude():
    assert atm.BASE_ALTITUDE_KM.shape == atm.NOMINAL_DENSITY.shape == atm.SCALE_HEIGHT_KM.shape == (28,)
    with pytest.raises(ValueError):
        atm.exponential_density(-1.0)


def test_uniform_grid_geometry():
    g = ShellGrid.uniform(200.0, 2000.0, 36)
    assert g.n == 36
    np.testing.assert_allclose(g.widths_km, 50.0, rtol=1e-13)
    assert g.centers_km[0] == pytest.approx(225.0) and g.centers_km[-1] == pytest.approx(1975.0)
    total = 4 / 3 * math.pi * ((R_EARTH_KM + 2000) ** 3 - (R_EARTH_KM + 200) ** 3)
    assert g.volumes_km3.sum() == pytest.approx(total, rel=1e-13)
    assert np.all(np.diff(g.volumes_km3) > 0)


def test_grid_validation_and_equality():
    with pytest.raises(ValueError):
        ShellGrid([300.0, 200.0])
    with pytest.raises(ValueError):
        ShellGrid([300.0])
    with pytest.raises(ValueError):
        ShellGrid([-10.0, 200.0])
    with pytest.raises(ValueError):
        ShellGrid.uniform(200, 300, 0)
    a, b = ShellGrid.uniform(200, 300, 2), ShellGrid([200, 250, 300])
    assert a == b and hash(a) == hash(b) and a != ShellGrid([200, 300])
    with pytest.raises(ValueError):
        a.edges_km[0] = 0.0  # read-only
