import pytest

from pyseislab.elastic.material import Material
from pyseislab.geology.geometry import HorizontalGeometry, InclinedGeometry
from pyseislab.geology.interface import Interface
from pyseislab.geology.layer import Layer
from pyseislab.geology.earth_model import EarthModel
from pyseislab.acquisition.cmp_acquisition import CMPAcquisition
from pyseislab.synthetic.earth_model_travel_time import (
    first_reflector_parameters, first_reflector_cmp_travel_times
)


def test_first_reflector_parameters():
    top = Interface(
        "Top",
        0,
        2000,
        HorizontalGeometry(0)
    )

    bottom = Interface(
        "Reflector",
        0,
        2000,
        HorizontalGeometry(1000)
    )

    material = Material(
        2000,
        1000,
        2200
    )

    layer = Layer(
        "Layer 1",
        top,
        bottom,
        material
    )

    model = EarthModel([layer])

    depth, vp = first_reflector_parameters(
        earth_model=model,
        x=1000
    )

    assert depth == 1000
    assert vp == 2000


def test_first_reflector_cmp_travel_times():
    top = Interface(
        "Top",
        0,
        2000,
        HorizontalGeometry(0)
    )

    bottom = Interface(
        "Reflector",
        0,
        2000,
        HorizontalGeometry(1000)
    )

    material = Material(
        2000,
        1000,
        2200
    )

    layer = Layer(
        "Layer 1",
        top,
        bottom,
        material
    )

    model = EarthModel([layer])

    acquisition = CMPAcquisition(
        midpoint=1000,
        offsets=[0, 1500]
    )

    gather = acquisition.create_gather()

    times = first_reflector_cmp_travel_times(
        earth_model=model,
        gather=gather
    )

    assert times == [1.0, 1.25]
def test_first_reflector_parameters_rejects_inclined_reflector():
    top = Interface(
        "Top",
        0,
        2000,
        HorizontalGeometry(0)
    )

    bottom = Interface(
        "Inclined Reflector",
        0,
        2000,
        InclinedGeometry(
            x0=0,
            z0=1000,
            slope=0.1
        )
    )

    material = Material(
        2000,
        1000,
        2200
    )

    layer = Layer(
        "Layer 1",
        top,
        bottom,
        material
    )

    model = EarthModel([layer])

    with pytest.raises(ValueError):
        first_reflector_parameters(
            earth_model=model,
            x=1000
        )

def test_first_reflector_parameters_rejects_inclined_top():
    top = Interface(
        "Inclined Top",
        0,
        2000,
        InclinedGeometry(
            x0=0,
            z0=0,
            slope=0.1
        )
    )

    bottom = Interface(
        "Reflector",
        0,
        2000,
        HorizontalGeometry(1000)
    )

    material = Material(
        2000,
        1000,
        2200
    )

    layer = Layer(
        "Layer 1",
        top,
        bottom,
        material
    )

    model = EarthModel([layer])

    with pytest.raises(ValueError):
        first_reflector_parameters(
            earth_model=model,
            x=1000
        )