import math

from pyseislab.elastic.material import Material
from pyseislab.geology.geometry import HorizontalGeometry
from pyseislab.geology.interface import Interface
from pyseislab.geology.layer import Layer
from pyseislab.geology.earth_model import EarthModel
from pyseislab.acquisition.source import Source
from pyseislab.acquisition.receiver import Receiver
from pyseislab.raytracing.ray import Ray
from pyseislab.raytracing.refraction import (
    two_layer_refraction_travel_time,
    find_refraction_point_golden,
    two_layer_refraction_ray,
    two_layer_refraction_parameters,
    two_layer_refraction_ray_from_earth_model,
    two_layer_refraction_travel_time_from_earth_model
)


def test_two_layer_refraction_travel_time():
    source = Source(0, 0)
    receiver = Receiver(1000, 1000)

    travel_time = two_layer_refraction_travel_time(
        source=source,
        receiver=receiver,
        interface_depth=500,
        velocity1=2000,
        velocity2=4000,
        x=500
    )

    length1 = math.sqrt(
        500**2 + 500**2
    )

    length2 = math.sqrt(
        500**2 + 500**2
    )

    expected_time = (
        length1 / 2000
        + length2 / 4000
    )

    assert abs(
        travel_time - expected_time
    ) < 1e-12

def test_refraction_point_shifts_toward_slower_medium():
    source = Source(0, 0)
    receiver = Receiver(1000, 1000)

    refraction_point = find_refraction_point_golden(
        source=source,
        receiver=receiver,
        interface_depth=500,
        velocity1=2000,
        velocity2=4000,
        xmin=0,
        xmax=1000
    )

    x, z = refraction_point

    assert 0 < x < 500

    assert abs(
        z - 500
    ) < 1e-12

def test_refraction_point_obeys_snells_law():
    source = Source(0, 0)
    receiver = Receiver(1000, 1000)

    velocity1 = 2000
    velocity2 = 4000
    interface_depth = 500

    x, z = find_refraction_point_golden(
        source=source,
        receiver=receiver,
        interface_depth=interface_depth,
        velocity1=velocity1,
        velocity2=velocity2,
        xmin=0,
        xmax=1000
    )

    length1 = math.sqrt(
        (x - source.x) ** 2
        + (z - source.z) ** 2
    )

    length2 = math.sqrt(
        (receiver.x - x) ** 2
        + (receiver.z - z) ** 2
    )

    sin_theta1 = (
        abs(x - source.x) / length1
    )

    sin_theta2 = (
        abs(receiver.x - x) / length2
    )

    ray_parameter1 = (
        sin_theta1 / velocity1
    )

    ray_parameter2 = (
        sin_theta2 / velocity2
    )

    assert abs(
        ray_parameter1 - ray_parameter2
    ) < 1e-9

def test_two_layer_refraction_ray():
    source = Source(0, 0)
    receiver = Receiver(1000, 1000)

    expected_point = find_refraction_point_golden(
        source=source,
        receiver=receiver,
        interface_depth=500,
        velocity1=2000,
        velocity2=4000,
        xmin=0,
        xmax=1000
    )

    ray = two_layer_refraction_ray(
        source=source,
        receiver=receiver,
        interface_depth=500,
        velocity1=2000,
        velocity2=4000,
        xmin=0,
        xmax=1000
    )

    assert isinstance(ray, Ray)

    assert ray.points[0] == (0, 0)
    assert ray.points[2] == (1000, 1000)

    assert abs(
        ray.points[1][0] - expected_point[0]
    ) < 1e-9

    assert abs(
        ray.points[1][1] - expected_point[1]
    ) < 1e-12

def test_two_layer_refraction_parameters():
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

    parameters = two_layer_refraction_parameters(
        earth_model=model,
        x=1000
    )

    (
        interface_depth,
        velocity1,
        velocity2,
        xmin,
        xmax,
    ) = parameters

    assert interface_depth == 800
    assert velocity1 == 2000
    assert velocity2 == 3000
    assert xmin == 0
    assert xmax == 2000

def test_two_layer_refraction_ray_from_earth_model():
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

    source = Source(0, 0)
    receiver = Receiver(1500, 2000)

    explicit_ray = two_layer_refraction_ray(
        source=source,
        receiver=receiver,
        interface_depth=800,
        velocity1=2000,
        velocity2=3000,
        xmin=0,
        xmax=2000
    )

    model_ray = two_layer_refraction_ray_from_earth_model(
        earth_model=model,
        source=source,
        receiver=receiver
    )

    assert len(model_ray.points) == 3

    assert model_ray.points[0] == explicit_ray.points[0]
    assert model_ray.points[2] == explicit_ray.points[2]

    assert abs(
        model_ray.points[1][0]
        - explicit_ray.points[1][0]
    ) < 1e-9

    assert abs(
        model_ray.points[1][1]
        - explicit_ray.points[1][1]
    ) < 1e-12

def test_two_layer_refraction_full_travel_time():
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

    source = Source(0, 0)
    receiver = Receiver(1500, 2000)

    # Rota 1:
    # EarthModel -> Ray -> segmentos -> velocidades -> tempo
    model_time = (
        two_layer_refraction_travel_time_from_earth_model(
            earth_model=model,
            source=source,
            receiver=receiver
        )
    )

    # Encontra independentemente o ponto ótimo
    refraction_x, _ = find_refraction_point_golden(
        source=source,
        receiver=receiver,
        interface_depth=800,
        velocity1=2000,
        velocity2=3000,
        xmin=0,
        xmax=2000
    )

    # Rota 2:
    # avalia diretamente T(x*) no ponto ótimo
    direct_time = two_layer_refraction_travel_time(
        source=source,
        receiver=receiver,
        interface_depth=800,
        velocity1=2000,
        velocity2=3000,
        x=refraction_x
    )

    assert abs(
        model_time - direct_time
    ) < 1e-9

def test_equal_velocities_produce_straight_ray():
    source = Source(0, 0)
    receiver = Receiver(1000, 1000)

    refraction_x, refraction_z = find_refraction_point_golden(
        source=source,
        receiver=receiver,
        interface_depth=500,
        velocity1=2000,
        velocity2=2000,
        xmin=0,
        xmax=1000
    )

    assert abs(
        refraction_x - 500
    ) < 1e-4

    assert abs(
        refraction_z - 500
    ) < 1e-12

def test_equal_velocities_travel_time_matches_straight_ray():
    source = Source(0, 0)
    receiver = Receiver(1000, 1000)

    velocity = 2000

    refraction_x, _ = find_refraction_point_golden(
        source=source,
        receiver=receiver,
        interface_depth=500,
        velocity1=velocity,
        velocity2=velocity,
        xmin=0,
        xmax=1000
    )

    numerical_time = two_layer_refraction_travel_time(
        source=source,
        receiver=receiver,
        interface_depth=500,
        velocity1=velocity,
        velocity2=velocity,
        x=refraction_x
    )

    straight_distance = math.sqrt(
        (receiver.x - source.x) ** 2
        + (receiver.z - source.z) ** 2
    )

    analytical_time = (
        straight_distance / velocity
    )

    assert abs(
        numerical_time - analytical_time
    ) < 1e-12