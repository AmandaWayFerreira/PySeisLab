
import math

import pytest

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.raytracing.vti_layered import (
    mixed_reflection_traveltime,
)


@pytest.mark.parametrize(
    "offset",
    [0.0, 250.0, 500.0, 1000.0, 1500.0, 2000.0],
)
def test_ray_tracer_matches_isotropic_analytical_solution(offset):

    velocity = 2500.0
    depth = 1000.0

    material = VTIMaterial(
        vp0=velocity,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.0,
        delta=0.0,
    )

    # Solução analítica independente
    analytical_time = (
        math.sqrt(4.0 * depth**2 + offset**2)
        / velocity
    )

    # Tempo calculado pelo traçador PySeisLab
    ray_time = mixed_reflection_traveltime(
        offset=offset,
        iso_thickness=500.0,
        iso_velocity=velocity,
        vti_thickness=500.0,
        vti_material=material,
    )

    error = abs(ray_time - analytical_time)

    # Tolerância temporal de 0,01 ms
    assert error < 1e-5, (
        f"Offset: {offset} m | "
        f"Analítico: {analytical_time:.9f} s | "
        f"Ray tracing: {ray_time:.9f} s | "
        f"Erro: {error * 1000:.6f} ms"
    )
