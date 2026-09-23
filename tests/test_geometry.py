import pytest

from pyseislab.geology.geometry import HorizontalGeometry, InclinedGeometry


def test_horizontal_geometry():
    geometry = HorizontalGeometry(500)

    assert geometry.z(0) == 500
    assert geometry.z(1000) == 500
    assert geometry.z(2000) == 500

def test_horizontal_geometry_rejects_negative_depth():
    with pytest.raises(ValueError):
        HorizontalGeometry(-500)


def test_inclined_geometry():
    geometry = InclinedGeometry(0, 500, 0.1)

    assert geometry.z(0) == 500
    assert geometry.z(1000) == 600
    assert geometry.z(2000) == 700

def test_inclined_geometry_negative_slope():
    geometry = InclinedGeometry(0, 700, -0.1)

    assert geometry.z(0) == 700
    assert geometry.z(1000) == 600
    assert geometry.z(2000) == 500    