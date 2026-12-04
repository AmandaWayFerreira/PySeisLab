
import math

import pytest

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.raytracing.vti_homogeneous import (
    homogeneous_vti_reflection_traveltime,
)


@pytest.mark.parametrize(
    "offset",
    [0.0, 250.0, 500.0, 1000.0, 1500.0, 2000.0],
)
def test_homogeneous_vti_isotropic_limit(offset):

    vp0 = 2500.0
    depth = 1000.0

    material = VTIMaterial(
        vp0=vp0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.0,
        delta=0.0,
    )

    calculated_time = (
        homogeneous_vti_reflection_traveltime(
            offset=offset,
            depth=depth,
            material=material,
        )
    )

    analytical_time = (
        math.sqrt(4.0 * depth**2 + offset**2)
        / vp0
    )

    assert abs(calculated_time - analytical_time) < 1e-5
