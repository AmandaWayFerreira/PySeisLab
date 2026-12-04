
import math
import pytest

from scipy.optimize import minimize_scalar

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.raytracing.vti_layered import (
    mixed_reflection_traveltime,
)

@pytest.mark.parametrize(
    "offset",
    [250.0, 500.0, 750.0, 1000.0, 1500.0, 2000.0],
)

def test_layered_ray_tracer_against_fermat(offset):

    h1 = 500.0
    h2 = 500.0

    v1 = 2000.0
    v2 = 2500.0

    #offset = 1000.0
    half_offset = offset / 2.0

    material = VTIMaterial(
        vp0=v2,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.0,
        delta=0.0,
    )

    # Referência independente:
    # minimização geométrica do tempo de trânsito
    def travel_time(a1):

        a2 = half_offset - a1

        length1 = math.hypot(h1, a1)
        length2 = math.hypot(h2, a2)

        return 2.0 * (
            length1 / v1
            + length2 / v2
        )

    result = minimize_scalar(
        travel_time,
        bounds=(0.0, half_offset),
        method="bounded",
        options={"xatol": 1e-9},
    )

    assert result.success

    reference_time = result.fun

    # Resultado do traçador PySeisLab
    ray_time = mixed_reflection_traveltime(
        offset=offset,
        iso_thickness=h1,
        iso_velocity=v1,
        vti_thickness=h2,
        vti_material=material,
    )

    error = abs(ray_time - reference_time)

    assert error < 1e-5, (
        f"Fermat: {reference_time:.9f} s | "
        f"PySeisLab: {ray_time:.9f} s | "
        f"Erro: {error * 1000:.6f} ms"
    )
