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

def test_mixed_reflection_offset_vertical():

    from pyseislab.elastic.vti_material import VTIMaterial
    from pyseislab.raytracing.vti_layered import (
        mixed_reflection_offset,
    )

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    offset = mixed_reflection_offset(
        p=0.0,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
    )

    assert abs(offset) < 1e-8

def test_mixed_reflection_time_vertical():

    from pyseislab.elastic.vti_material import VTIMaterial
    from pyseislab.raytracing.vti_layered import (
        mixed_reflection_time,
    )

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    time = mixed_reflection_time(
        p=0.0,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
    )

    expected_time = 2.0 * (
        500.0 / 2000.0
        + 500.0 / 2500.0
    )

    assert abs(time - expected_time) < 1e-8

def test_ray_parameter_from_offset_vertical():

    from pyseislab.elastic.vti_material import VTIMaterial
    from pyseislab.raytracing.vti_layered import (
        ray_parameter_from_offset,
    )

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    p = ray_parameter_from_offset(
        offset=0.0,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
    )

    assert p == 0.0

def test_ray_parameter_from_nonzero_offset():

    from pyseislab.elastic.vti_material import VTIMaterial
    from pyseislab.raytracing.vti_layered import (
        ray_parameter_from_offset,
        mixed_reflection_offset,
    )

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    target_offset = 500.0

    p = ray_parameter_from_offset(
        offset=target_offset,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
    )

    calculated_offset = mixed_reflection_offset(
        p=p,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
    )

    assert p > 0.0

    assert abs(
        calculated_offset - target_offset
    ) < 1e-6

def test_mixed_reflection_traveltime_vertical():

    from pyseislab.elastic.vti_material import VTIMaterial
    from pyseislab.raytracing.vti_layered import (
        mixed_reflection_traveltime,
    )

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    time = mixed_reflection_traveltime(
        offset=0.0,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
    )

    expected_time = 0.9

    assert abs(time - expected_time) < 1e-8

def test_mixed_reflection_traveltime_nonzero_offset():

    from pyseislab.elastic.vti_material import VTIMaterial
    from pyseislab.raytracing.vti_layered import (
        mixed_reflection_traveltime,
    )

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    time_zero = mixed_reflection_traveltime(
        offset=0.0,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
    )

    time_500 = mixed_reflection_traveltime(
        offset=500.0,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
    )

    assert time_500 > time_zero

def test_vti_anisotropy_changes_traveltime():

    from pyseislab.elastic.vti_material import VTIMaterial
    from pyseislab.raytracing.vti_layered import (
        mixed_reflection_traveltime,
    )

    material_iso = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.0,
        delta=0.0,
    )

    material_vti = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    time_iso = mixed_reflection_traveltime(
        offset=500.0,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material_iso,
    )

    time_vti = mixed_reflection_traveltime(
        offset=500.0,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material_vti,
    )

    assert time_vti < time_iso

def test_mixed_reflection_isotropic_nmo_limit():

    import math

    from pyseislab.elastic.vti_material import VTIMaterial
    from pyseislab.raytracing.vti_layered import (
        mixed_reflection_traveltime,
    )

    material_iso = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.0,
        delta=0.0,
    )

    h1 = 500.0
    v1 = 2000.0

    h2 = 500.0
    v2 = 2500.0

    t1 = 2.0 * h1 / v1
    t2 = 2.0 * h2 / v2

    t0 = t1 + t2

    vrms = math.sqrt(
        (v1**2 * t1 + v2**2 * t2) / t0
    )

    offset = 100.0

    time_solver = mixed_reflection_traveltime(
        offset=offset,
        iso_thickness=h1,
        iso_velocity=v1,
        vti_thickness=h2,
        vti_material=material_iso,
    )

    time_nmo = math.sqrt(
        t0**2 + offset**2 / vrms**2
    )

    assert abs(time_solver - time_nmo) < 1e-4

def test_delta_influences_small_offset_moveout():

    from pyseislab.elastic.vti_material import VTIMaterial
    from pyseislab.raytracing.vti_layered import (
        mixed_reflection_traveltime,
    )

    material_delta_zero = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.0,
    )

    material_delta_positive = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    common_parameters = dict(
        offset=100.0,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
    )

    time_delta_zero = mixed_reflection_traveltime(
        vti_material=material_delta_zero,
        **common_parameters,
    )

    time_delta_positive = mixed_reflection_traveltime(
        vti_material=material_delta_positive,
        **common_parameters,
    )

    assert time_delta_positive < time_delta_zero

def test_mixed_vti_nmo_velocity_small_offset():

    import math

    from pyseislab.elastic.vti_material import VTIMaterial
    from pyseislab.raytracing.vti_layered import (
        mixed_reflection_traveltime,
    )

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    h1 = 500.0
    v1 = 2000.0

    h2 = 500.0
    vp0 = 2500.0

    # Tempos verticais de ida e volta
    t1 = 2.0 * h1 / v1
    t2 = 2.0 * h2 / vp0

    t0 = t1 + t2

    # Velocidade NMO da camada VTI
    vnmo_vti = vp0 * math.sqrt(
        1.0 + 2.0 * material.delta
    )

    # Velocidade NMO efetiva das duas camadas
    vnmo_effective = math.sqrt(
        (v1**2 * t1 + vnmo_vti**2 * t2)
        / t0
    )

    # Pequeno offset
    offset = 100.0

    # Tempo calculado pelo solver
    time_solver = mixed_reflection_traveltime(
        offset=offset,
        iso_thickness=h1,
        iso_velocity=v1,
        vti_thickness=h2,
        vti_material=material,
    )

    # Tempo previsto pela aproximação NMO
    time_nmo = math.sqrt(
        t0**2 + offset**2 / vnmo_effective**2
    )

    # Comparação com tolerância de 0,1 ms
    assert abs(time_solver - time_nmo) < 1e-4

def test_mixed_reflection_traveltime_curve():

    from pyseislab.elastic.vti_material import VTIMaterial
    from pyseislab.raytracing.vti_layered import (
        mixed_reflection_traveltime_curve,
    )

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    offsets = [0.0, 100.0, 200.0, 300.0]

    times = mixed_reflection_traveltime_curve(
        offsets=offsets,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
    )

    assert len(times) == len(offsets)

    assert abs(times[0] - 0.9) < 1e-8

    assert all(
        times[i] < times[i + 1]
        for i in range(len(times) - 1)
    )

def test_three_layer_reflection_traveltimes_vertical():

    from pyseislab.elastic.vti_material import VTIMaterial
    from pyseislab.raytracing.vti_layered import (
        three_layer_reflection_traveltimes,
    )

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=0.08,
    )

    first, second = three_layer_reflection_traveltimes(
        offsets=[0.0],
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
    )

    assert abs(first[0] - 0.50) < 1e-10
    assert abs(second[0] - 0.90) < 1e-10