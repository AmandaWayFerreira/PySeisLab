import pytest
import math

from pyseislab.elastic.vti_material import (
    VTIMaterial,
)

from pyseislab.elastic.slowness import (
    qp_slowness_vector,
)

from pyseislab.elastic.christoffel import (
    phase_velocities_xz,
)

def test_qp_slowness_vector_vertical():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    sx, sz = qp_slowness_vector(
        material=material,
        theta=0.0,
    )

    assert sx == pytest.approx(
        0.0,
        abs=1e-12,
    )

    assert sz == pytest.approx(
        1.0 / material.vp0
    )

def test_qp_slowness_vector_horizontal():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    sx, sz = qp_slowness_vector(
        material=material,
        theta=math.pi / 2.0,
    )

    expected_v_qp = (
        material.vp0
        * math.sqrt(
            1.0 + 2.0 * material.epsilon
        )
    )

    assert sx == pytest.approx(
        1.0 / expected_v_qp
    )

    assert sz == pytest.approx(
        0.0,
        abs=1e-12,
    )

def test_qp_slowness_vector_magnitude():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    theta = math.radians(
        45.0
    )

    sx, sz = qp_slowness_vector(
        material=material,
        theta=theta,
    )

    v_qp, _ = phase_velocities_xz(
        material=material,
        theta=theta,
    )

    slowness_magnitude = math.sqrt(
        sx ** 2
        + sz ** 2
    )

    assert slowness_magnitude == pytest.approx(
        1.0 / v_qp
    )