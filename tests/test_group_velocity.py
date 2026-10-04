import math

import pytest

from pyseislab.elastic.vti_material import (
    VTIMaterial,
)

from pyseislab.elastic.group_velocity import (
    qp_group_velocity_xz,
    qp_group_angle,
)
from pyseislab.elastic.slowness import (
    qp_slowness_vector,
)


def test_qp_group_velocity_isotropic():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.0,
        delta=0.0,
    )

    theta = math.radians(
        45.0
    )

    vgx, vgz = qp_group_velocity_xz(
        material=material,
        theta=theta,
    )

    expected_vgx = (
        material.vp0
        * math.sin(theta)
    )

    expected_vgz = (
        material.vp0
        * math.cos(theta)
    )

    assert vgx == pytest.approx(
        expected_vgx,
        rel=1e-8,
    )

    assert vgz == pytest.approx(
        expected_vgz,
        rel=1e-8,
    )

def test_qp_group_velocity_slowness_reciprocity():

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

    vgx, vgz = qp_group_velocity_xz(
        material=material,
        theta=theta,
    )

    reciprocity = (
        sx * vgx
        + sz * vgz
    )

    assert reciprocity == pytest.approx(
        1.0,
        rel=1e-8,
    )

def test_qp_group_angle_isotropic():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.0,
        delta=0.0,
    )

    theta = math.radians(
        45.0
    )

    psi = qp_group_angle(
        material=material,
        theta=theta,
    )

    assert psi == pytest.approx(
        theta,
        abs=1e-8,
    )