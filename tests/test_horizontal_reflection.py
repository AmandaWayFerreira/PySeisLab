from pyseislab.acquisition.source import Source
from pyseislab.acquisition.receiver import Receiver
from pyseislab.acquisition.pair import SourceReceiverPair
from pyseislab.raytracing.ray import Ray
from pyseislab.elastic.material import Material
from pyseislab.geology.geometry import HorizontalGeometry
from pyseislab.geology.interface import Interface
from pyseislab.geology.layer import Layer
from pyseislab.geology.earth_model import EarthModel
from pyseislab.synthetic.reflection_time import homogeneous_reflection_time
from pyseislab.raytracing.horizontal_reflection import (
    horizontal_reflection_ray,
    first_reflector_ray,
    first_reflector_travel_time,
    numerical_horizontal_reflection_ray,
    numerical_first_reflector_ray,
    numerical_first_reflector_travel_time,
)

def test_horizontal_reflection_ray():
    source = Source(250, 0)
    receiver = Receiver(1750, 0)

    pair = SourceReceiverPair(
        source,
        receiver
    )

    ray = horizontal_reflection_ray(
        pair=pair,
        depth=1000
    )

    assert isinstance(ray, Ray)

    assert ray.points == [
        (250, 0),
        (1000, 1000),
        (1750, 0),
    ]

    assert ray.length == 2500

def test_horizontal_reflection_zero_offset():
    source = Source(1000, 0)
    receiver = Receiver(1000, 0)

    pair = SourceReceiverPair(
        source,
        receiver
    )

    ray = horizontal_reflection_ray(
        pair=pair,
        depth=1000
    )

    assert ray.points == [
        (1000, 0),
        (1000, 1000),
        (1000, 0),
    ]

    assert ray.length == 2000

def test_first_reflector_ray_from_earth_model():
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

    source = Source(250, 0)
    receiver = Receiver(1750, 0)

    pair = SourceReceiverPair(
        source,
        receiver
    )

    ray = first_reflector_ray(
        earth_model=model,
        pair=pair
    )

    assert ray.points == [
        (250, 0),
        (1000, 1000),
        (1750, 0),
    ]

    assert ray.length == 2500

def test_first_reflector_travel_time_matches_analytical_solution():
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

    source = Source(250, 0)
    receiver = Receiver(1750, 0)

    pair = SourceReceiverPair(
        source,
        receiver
    )

    ray_time = first_reflector_travel_time(
        earth_model=model,
        pair=pair
    )

    analytical_time = homogeneous_reflection_time(
        depth=1000,
        vp=2000,
        offset=1500
    )

    assert ray_time == 1.25
    assert analytical_time == 1.25
    assert ray_time == analytical_time

def test_numerical_ray_matches_analytical_ray():
    source = Source(250, 0)
    receiver = Receiver(1750, 0)

    pair = SourceReceiverPair(
        source,
        receiver
    )

    analytical_ray = horizontal_reflection_ray(
        pair=pair,
        depth=1000
    )

    numerical_ray = numerical_horizontal_reflection_ray(
        pair=pair,
        depth=1000
    )

    assert numerical_ray.points[0] == analytical_ray.points[0]
    assert numerical_ray.points[2] == analytical_ray.points[2]

    assert abs(
        numerical_ray.points[1][0]
        - analytical_ray.points[1][0]
    ) < 1e-4

    assert numerical_ray.points[1][1] == analytical_ray.points[1][1]

    assert abs(
        numerical_ray.length
        - analytical_ray.length
    ) < 1e-6
    
def test_numerical_first_reflector_ray_from_earth_model():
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

    source = Source(250, 0)
    receiver = Receiver(1750, 0)

    pair = SourceReceiverPair(
        source,
        receiver
    )

    numerical_ray = numerical_first_reflector_ray(
        earth_model=model,
        pair=pair
    )

    analytical_ray = first_reflector_ray(
        earth_model=model,
        pair=pair
    )

    assert numerical_ray.points[0] == analytical_ray.points[0]
    assert numerical_ray.points[2] == analytical_ray.points[2]

    assert abs(
        numerical_ray.points[1][0]
        - analytical_ray.points[1][0]
    ) < 1e-4

    assert numerical_ray.points[1][1] == analytical_ray.points[1][1]

    assert abs(
        numerical_ray.length
        - analytical_ray.length
    ) < 1e-6

def test_numerical_travel_time_matches_analytical_solutions():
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

    source = Source(250, 0)
    receiver = Receiver(1750, 0)

    pair = SourceReceiverPair(
        source,
        receiver
    )

    numerical_time = numerical_first_reflector_travel_time(
        earth_model=model,
        pair=pair
    )

    ray_analytical_time = first_reflector_travel_time(
        earth_model=model,
        pair=pair
    )

    equation_analytical_time = homogeneous_reflection_time(
        depth=1000,
        vp=2000,
        offset=1500
    )

    assert abs(
        numerical_time - ray_analytical_time
    ) < 1e-9

    assert abs(
        numerical_time - equation_analytical_time
    ) < 1e-9

def test_numerical_travel_times_match_moveout_curve():
    top = Interface(
        "Top",
        0,
        3000,
        HorizontalGeometry(0)
    )

    bottom = Interface(
        "Reflector",
        0,
        3000,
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

    midpoint = 1500

    offsets = [
        0,
        250,
        500,
        750,
        1000,
        1250,
        1500,
    ]

    for offset in offsets:
        source = Source(
            midpoint - offset / 2,
            0
        )

        receiver = Receiver(
            midpoint + offset / 2,
            0
        )

        pair = SourceReceiverPair(
            source,
            receiver
        )

        numerical_time = numerical_first_reflector_travel_time(
            earth_model=model,
            pair=pair
        )

        analytical_time = homogeneous_reflection_time(
            depth=1000,
            vp=2000,
            offset=offset
        )

        assert abs(
            numerical_time - analytical_time
        ) < 1e-9