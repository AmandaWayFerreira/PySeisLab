import math

import pytest

from pyseislab.elastic.vti_material import (
    VTIMaterial,
)

from pyseislab.raytracing.vti_layered import (
    phase_angle_from_ray_parameter,
    vti_layer_contribution,
    isotropic_layer_contribution,
)

from pyseislab.elastic.christoffel import (
    phase_velocities_xz,
)

from pyseislab.elastic.group_velocity import (
    qp_group_velocity_xz,
    qp_group_angle,
)


def test_phase_angle_from_ray_parameter_isotropic():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.0,
        delta=0.0,
    )

    expected_theta = math.radians(
        30.0
    )

    p = (
        math.sin(expected_theta)
        / material.vp0
    )

    calculated_theta = (
        phase_angle_from_ray_parameter(
            material=material,
            p=p,
        )
    )

    assert calculated_theta == pytest.approx(
        expected_theta,
        abs=1e-8,
    )

def test_phase_angle_from_ray_parameter_vti():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    expected_theta = math.radians(
        45.0
    )

    v_qp, _ = phase_velocities_xz(
        material=material,
        theta=expected_theta,
    )

    p = (
        math.sin(expected_theta)
        / v_qp
    )

    calculated_theta = (
        phase_angle_from_ray_parameter(
            material=material,
            p=p,
        )
    )

    assert calculated_theta == pytest.approx(
        expected_theta,
        abs=1e-8,
    )

def test_vti_layer_contribution_isotropic_limit():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.0,
        delta=0.0,
    )

    thickness = 500.0

    theta = math.radians(
        30.0
    )

    p = (
        math.sin(theta)
        / material.vp0
    )

    dx, dt = vti_layer_contribution(
        thickness=thickness,
        material=material,
        p=p,
    )

    expected_dx = (
        thickness
        * math.tan(theta)
    )

    expected_dt = (
        thickness
        / (
            material.vp0
            * math.cos(theta)
        )
    )

    assert dx == pytest.approx(
        expected_dx,
        rel=1e-8,
    )

    assert dt == pytest.approx(
        expected_dt,
        rel=1e-8,
    )

def test_vti_layer_contribution_anisotropic():

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    thickness = 500.0

    theta = math.radians(
        45.0
    )

    v_qp, _ = phase_velocities_xz(
        material=material,
        theta=theta,
    )

    p = (
        math.sin(theta)
        / v_qp
    )

    dx, dt = vti_layer_contribution(
        thickness=thickness,
        material=material,
        p=p,
    )

    vgx, vgz = qp_group_velocity_xz(
        material=material,
        theta=theta,
    )

    psi = qp_group_angle(
        material=material,
        theta=theta,
    )

    expected_dx = (
        thickness
        * math.tan(psi)
    )

    expected_dt = (
        thickness
        / vgz
    )

    assert dx == pytest.approx(
        expected_dx,
        rel=1e-8,
    )

    assert dt == pytest.approx(
        expected_dt,
        rel=1e-8,
    )

    # No VTI escolhido, fase e grupo
    # não possuem a mesma direção.
    phase_dx = (
        thickness
        * math.tan(theta)
    )

    assert dx != pytest.approx(
        phase_dx,
        rel=1e-3,
    )

def test_isotropic_layer_contribution():

    thickness = 500.0
    velocity = 2000.0

    theta = math.radians(
        30.0
    )

    p = (
        math.sin(theta)
        / velocity
    )

    dx, dt = isotropic_layer_contribution(
        thickness=thickness,
        velocity=velocity,
        p=p,
    )

    expected_dx = (
        thickness
        * math.tan(theta)
    )

    expected_dt = (
        thickness
        / (
            velocity
            * math.cos(theta)
        )
    )

    assert dx == pytest.approx(
        expected_dx,
        rel=1e-10,
    )

    assert dt == pytest.approx(
        expected_dt,
        rel=1e-10,
    )