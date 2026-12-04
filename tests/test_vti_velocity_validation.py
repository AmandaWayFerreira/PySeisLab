
import math

import pytest

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.elastic.christoffel import phase_velocities_xz
from pyseislab.elastic.group_velocity import (
    qp_group_velocity_xz,
    qp_group_angle,
)


@pytest.mark.parametrize(
    "angle_degrees",
    [0.0, 15.0, 30.0, 45.0, 60.0],
)
def test_qp_velocity_isotropic_limit(angle_degrees):

    vp0 = 2500.0
    vs0 = 1250.0

    material = VTIMaterial(
        vp0=vp0,
        vs0=vs0,
        rho=2300.0,
        epsilon=0.0,
        delta=0.0,
    )

    theta = math.radians(angle_degrees)

    # Velocidades de fase
    v_qp, v_qsv = phase_velocities_xz(
        material=material,
        theta=theta,
    )

    assert abs(v_qp - vp0) < 1e-5
    assert abs(v_qsv - vs0) < 1e-5

    # Componentes da velocidade de grupo
    vgx, vgz = qp_group_velocity_xz(
        material=material,
        theta=theta,
    )

    expected_vgx = vp0 * math.sin(theta)
    expected_vgz = vp0 * math.cos(theta)

    assert abs(vgx - expected_vgx) < 1e-3
    assert abs(vgz - expected_vgz) < 1e-3

    # Módulo da velocidade de grupo
    group_speed = math.hypot(vgx, vgz)

    assert abs(group_speed - vp0) < 1e-3

    # Direção do raio
    group_angle = qp_group_angle(
        material=material,
        theta=theta,
    )

    assert abs(group_angle - theta) < 1e-6



def test_qp_vti_vertical_horizontal_phase_velocities():

    vp0 = 2500.0
    epsilon = 0.15

    material = VTIMaterial(
        vp0=vp0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=epsilon,
        delta=0.08,
    )

    # Propagação vertical
    v_vertical, _ = phase_velocities_xz(
        material=material,
        theta=0.0,
    )

    # Propagação horizontal
    v_horizontal, _ = phase_velocities_xz(
        material=material,
        theta=math.pi / 2,
    )

    expected_vertical = vp0

    expected_horizontal = (
        vp0 * math.sqrt(1.0 + 2.0 * epsilon)
    )

    assert abs(v_vertical - expected_vertical) < 1e-6

    assert abs(v_horizontal - expected_horizontal) < 1e-6


@pytest.mark.parametrize(
    "angle_degrees",
    [15.0, 30.0, 45.0, 60.0],
)
def test_vti_group_velocity_projection(angle_degrees):

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    theta = math.radians(angle_degrees)

    # Velocidade de fase qP
    v_phase, _ = phase_velocities_xz(
        material=material,
        theta=theta,
    )

    # Componentes da velocidade de grupo qP
    vgx, vgz = qp_group_velocity_xz(
        material=material,
        theta=theta,
    )

    # Projeção da velocidade de grupo
    # na direção da normal à frente de onda
    projection = (
        vgx * math.sin(theta)
        + vgz * math.cos(theta)
    )

    assert abs(projection - v_phase) < 1e-6


@pytest.mark.parametrize(
    "angle_degrees",
    [15.0, 30.0, 45.0, 60.0],
)
def test_vti_group_velocity_analytical(angle_degrees):

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    theta = math.radians(angle_degrees)

    s = math.sin(theta)
    c = math.cos(theta)

    c11 = material.c11
    c33 = material.c33
    c55 = material.c55
    c13 = material.c13

    # Elementos da matriz de Christoffel
    a = c11 * s**2 + c55 * c**2
    d = c55 * s**2 + c33 * c**2
    b = (c13 + c55) * s * c

    # Derivadas analíticas dos elementos
    da = 2.0 * (c11 - c55) * s * c
    dd = 2.0 * (c55 - c33) * s * c
    db = (c13 + c55) * (c**2 - s**2)

    discriminant = math.sqrt(
        (a - d)**2 + 4.0 * b**2
    )

    lambda_plus = (a + d + discriminant) / 2.0

    d_discriminant = (
        (a - d) * (da - dd) + 4.0 * b * db
    ) / discriminant

    d_lambda = (
        da + dd + d_discriminant
    ) / 2.0

    # Velocidade de fase e derivada analítica
    v_phase = math.sqrt(lambda_plus / material.rho)

    dv_dtheta = (
        d_lambda / (2.0 * material.rho * v_phase)
    )

    # Velocidade de grupo de referência
    expected_vgx = v_phase * s + dv_dtheta * c
    expected_vgz = v_phase * c - dv_dtheta * s

    # Velocidade de grupo do PySeisLab
    vgx, vgz = qp_group_velocity_xz(
        material=material,
        theta=theta,
    )

    assert abs(vgx - expected_vgx) < 1e-3
    assert abs(vgz - expected_vgz) < 1e-3
