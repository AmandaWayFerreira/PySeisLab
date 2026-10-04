import pytest

from pyseislab.elastic.vti_material import (
    VTIMaterial,
)


def test_vti_material_creation():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    assert material.vp0 == pytest.approx(
        2500.0
    )

    assert material.vs0 == pytest.approx(
        1250.0
    )

    assert material.rho == pytest.approx(
        2300.0
    )

    assert material.epsilon == pytest.approx(
        0.15
    )

    assert material.delta == pytest.approx(
        0.08
    )

def test_vti_material_c33():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    expected_c33 = (
        2300.0
        * 2500.0 ** 2
    )

    assert material.c33 == pytest.approx(
        expected_c33
    )

def test_vti_material_c55():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    expected_c55 = (
        2300.0
        * 1250.0 ** 2
    )

    assert material.c55 == pytest.approx(
        expected_c55
    )

def test_vti_material_c11():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    expected_c33 = (
        2300.0
        * 2500.0 ** 2
    )

    expected_c11 = (
        expected_c33
        * (1.0 + 2.0 * 0.15)
    )

    assert material.c11 == pytest.approx(
        expected_c11
    )

def test_vti_material_c13():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    c33 = (
        2300.0
        * 2500.0 ** 2
    )

    c55 = (
        2300.0
        * 1250.0 ** 2
    )

    difference = (
        c33 - c55
    )

    expected_c13 = (
        (
            difference ** 2
            + 2.0
            * 0.08
            * c33
            * difference
        ) ** 0.5
        - c55
    )

    assert material.c13 == pytest.approx(
        expected_c13
    )