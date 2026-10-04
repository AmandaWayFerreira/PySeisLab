import pytest
import math

from pyseislab.elastic.vti_material import (
    VTIMaterial,
)

from pyseislab.elastic.christoffel import (
    christoffel_matrix_xz,
    phase_velocities_xz,
)


def test_christoffel_matrix_vertical():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    matrix = christoffel_matrix_xz(
        material=material,
        theta=0.0,
    )

    assert matrix[0][0] == pytest.approx(
        material.c55
    )

    assert matrix[0][1] == pytest.approx(
        0.0,
        abs=1e-12,
    )

    assert matrix[1][0] == pytest.approx(
        0.0,
        abs=1e-12,
    )

    assert matrix[1][1] == pytest.approx(
        material.c33
    )

def test_christoffel_matrix_horizontal():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    matrix = christoffel_matrix_xz(
        material=material,
        theta=math.pi / 2.0,
    )

    assert matrix[0][0] == pytest.approx(
        material.c11
    )

    assert matrix[0][1] == pytest.approx(
        0.0,
        abs=1e-6,
    )

    assert matrix[1][0] == pytest.approx(
        0.0,
        abs=1e-6,
    )

    assert matrix[1][1] == pytest.approx(
        material.c55
    )

def test_phase_velocities_vertical():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    v_qp, v_qsv = phase_velocities_xz(
        material=material,
        theta=0.0,
    )

    assert v_qp == pytest.approx(
        material.vp0
    )

    assert v_qsv == pytest.approx(
        material.vs0
    )

def test_phase_velocities_horizontal():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    v_qp, v_qsv = phase_velocities_xz(
        material=material,
        theta=math.pi / 2.0,
    )

    expected_v_qp = (
        material.vp0
        * math.sqrt(
            1.0 + 2.0 * material.epsilon
        )
    )

    assert v_qp == pytest.approx(
        expected_v_qp
    )

    assert v_qsv == pytest.approx(
        material.vs0
    )

def test_phase_velocities_isotropic_limit():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.0,
        delta=0.0,
    )

    angles = [
        0.0,
        math.radians(15.0),
        math.radians(30.0),
        math.radians(45.0),
        math.radians(60.0),
        math.radians(75.0),
        math.radians(90.0),
    ]

    for theta in angles:

        v_qp, v_qsv = phase_velocities_xz(
            material=material,
            theta=theta,
        )

        assert v_qp == pytest.approx(
            material.vp0,
            rel=1e-12,
        )

        assert v_qsv == pytest.approx(
            material.vs0,
            rel=1e-12,
        )