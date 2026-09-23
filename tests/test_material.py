import pytest

from pyseislab.elastic.material import Material


def test_material_creation():
    material = Material(2000, 1000, 2200)

    assert material.vp == 2000
    assert material.vs == 1000
    assert material.rho == 2200



def test_material_rejects_negative_vp():
    with pytest.raises(ValueError):
        Material(-2000, 1000, 2200)


def test_material_rejects_vp_less_than_vs():
    with pytest.raises(ValueError):
        Material(1000, 2000, 2200)


def test_material_rejects_negative_density():
    with pytest.raises(ValueError):
        Material(2000, 1000, -2200)


def test_shear_modulus():
    material = Material(2000, 1000, 2200)

    assert material.mu == 2200000000


def test_first_lame_parameter():
    material = Material(2000, 1000, 2200)

    assert material.lambda_ == 4400000000


def test_bulk_modulus():
    material = Material(2000, 1000, 2200)

    assert material.bulk_modulus == pytest.approx(5866666666.666667)

def test_material_rejects_negative_vs():
    with pytest.raises(ValueError):
        Material(2000, -1000, 2200)