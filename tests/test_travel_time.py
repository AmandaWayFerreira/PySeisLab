from pyseislab.elastic.material import Material
from pyseislab.geology.geometry import HorizontalGeometry
from pyseislab.geology.interface import Interface
from pyseislab.geology.layer import Layer
from pyseislab.geology.earth_model import EarthModel 

from pyseislab.raytracing.ray import Ray
from pyseislab.raytracing.travel_time import (
    ray_travel_time_from_velocities,
    two_layer_ray_travel_time,
    )


def test_ray_travel_time_from_velocities():
    ray = Ray([
        (0, 0),
        (600, 800),
        (1500, 2000),
    ])

    velocities = [
        2000,
        3000,
    ]

    travel_time = ray_travel_time_from_velocities(
        ray=ray,
        velocities=velocities
    )

    expected_time = (
        1000 / 2000
        + 1500 / 3000
    )

    assert abs(
        travel_time - expected_time
    ) < 1e-12

def test_two_layer_ray_travel_time_from_earth_model():
    top = Interface(
        "Surface",
        0,
        2000,
        HorizontalGeometry(0)
    )

    interface = Interface(
        "Interface",
        0,
        2000,
        HorizontalGeometry(800)
    )

    bottom = Interface(
        "Bottom",
        0,
        2000,
        HorizontalGeometry(2000)
    )

    material1 = Material(
        2000,
        1000,
        2200
    )

    material2 = Material(
        3000,
        1500,
        2400
    )

    layer1 = Layer(
        "Layer 1",
        top,
        interface,
        material1
    )

    layer2 = Layer(
        "Layer 2",
        interface,
        bottom,
        material2
    )

    model = EarthModel([
        layer1,
        layer2,
    ])

    ray = Ray([
        (0, 0),
        (600, 800),
        (1500, 2000),
    ])

    travel_time = two_layer_ray_travel_time(
        ray=ray,
        earth_model=model
    )

    expected_time = (
        1000 / 2000
        + 1500 / 3000
    )

    assert abs(
        travel_time - expected_time
    ) < 1e-12