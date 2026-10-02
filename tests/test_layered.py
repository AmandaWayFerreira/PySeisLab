import math

from pyseislab.elastic.material import Material
from pyseislab.geology.geometry import HorizontalGeometry
from pyseislab.geology.interface import Interface
from pyseislab.geology.layer import Layer
from pyseislab.geology.earth_model import EarthModel
from pyseislab.acquisition.source import Source
from pyseislab.acquisition.receiver import Receiver
from pyseislab.raytracing.layered import (
    horizontal_offset_from_ray_parameter,
    horizontal_offsets_from_ray_parameter,
    find_ray_parameter_bisection,
    ray_angles_from_parameter,
    layered_ray_points,
    layered_ray_from_parameter,
    layered_ray_travel_time,
    layered_ray_from_offset,
    layered_parameters_from_earth_model,
    layered_ray_from_earth_model,
    layered_travel_time_from_earth_model,
)


def test_horizontal_offset_from_ray_parameter():
    thicknesses = [
        500,
        500,
        500,
    ]

    velocities = [
        2000,
        2500,
        3000,
    ]

    ray_parameter = 2e-4

    offset = horizontal_offset_from_ray_parameter(
        thicknesses=thicknesses,
        velocities=velocities,
        ray_parameter=ray_parameter
    )

    expected_offset = 0.0

    for thickness, velocity in zip(
        thicknesses,
        velocities
    ):
        pv = ray_parameter * velocity

        expected_offset += (
            thickness
            * pv
            / math.sqrt(1 - pv ** 2)
        )

    assert abs(
        offset - expected_offset
    ) < 1e-12

def test_zero_ray_parameter_produces_zero_offset():
    thicknesses = [
        500,
        700,
        300,
    ]

    velocities = [
        1800,
        2400,
        3200,
    ]

    offset = horizontal_offset_from_ray_parameter(
        thicknesses=thicknesses,
        velocities=velocities,
        ray_parameter=0
    )

    assert offset == 0.0

def test_bisection_recovers_known_ray_parameter():
    thicknesses = [
        500,
        500,
        500,
    ]

    velocities = [
        2000,
        2500,
        3000,
    ]

    known_ray_parameter = 2e-4

    target_offset = horizontal_offset_from_ray_parameter(
        thicknesses=thicknesses,
        velocities=velocities,
        ray_parameter=known_ray_parameter
    )

    recovered_ray_parameter = find_ray_parameter_bisection(
        thicknesses=thicknesses,
        velocities=velocities,
        target_offset=target_offset
    )

    assert abs(
        recovered_ray_parameter
        - known_ray_parameter
    ) < 1e-10

def test_ray_angles_from_parameter():
    velocities = [
        2000,
        2500,
        3000,
    ]

    ray_parameter = 2e-4

    angles = ray_angles_from_parameter(
        velocities=velocities,
        ray_parameter=ray_parameter
    )

    expected_angles = [
        math.asin(0.4),
        math.asin(0.5),
        math.asin(0.6),
    ]

    assert len(angles) == 3

    for angle, expected in zip(
        angles,
        expected_angles
    ):
        assert abs(
            angle - expected
        ) < 1e-12

def test_individual_horizontal_offsets_match_total_offset():
    thicknesses = [
        500,
        500,
        500,
    ]

    velocities = [
        2000,
        2500,
        3000,
    ]

    ray_parameter = 2e-4

    offsets = horizontal_offsets_from_ray_parameter(
        thicknesses=thicknesses,
        velocities=velocities,
        ray_parameter=ray_parameter
    )

    total_offset = horizontal_offset_from_ray_parameter(
        thicknesses=thicknesses,
        velocities=velocities,
        ray_parameter=ray_parameter
    )

    assert len(offsets) == 3

    assert abs(
        sum(offsets) - total_offset
    ) < 1e-12

def test_layered_ray_points_match_total_offset():
    source = Source(0, 0)

    thicknesses = [
        500,
        500,
        500,
    ]

    velocities = [
        2000,
        2500,
        3000,
    ]

    ray_parameter = 2e-4

    points = layered_ray_points(
        source=source,
        thicknesses=thicknesses,
        velocities=velocities,
        ray_parameter=ray_parameter
    )

    total_offset = horizontal_offset_from_ray_parameter(
        thicknesses=thicknesses,
        velocities=velocities,
        ray_parameter=ray_parameter
    )

    assert len(points) == 4

    assert points[0] == (
        source.x,
        source.z
    )

    assert abs(
        points[-1][0]
        - (source.x + total_offset)
    ) < 1e-12

    assert abs(
        points[-1][1] - 1500
    ) < 1e-12

def test_layered_ray_segment_lengths():
    source = Source(0, 0)

    thicknesses = [
        500,
        500,
        500,
    ]

    velocities = [
        2000,
        2500,
        3000,
    ]

    ray_parameter = 2e-4

    ray = layered_ray_from_parameter(
        source=source,
        thicknesses=thicknesses,
        velocities=velocities,
        ray_parameter=ray_parameter
    )

    assert len(ray.points) == 4
    assert len(ray.segments) == 3
    assert len(ray.segment_lengths) == 3

    expected_lengths = []

    for thickness, velocity in zip(
        thicknesses,
        velocities
    ):
        pv = ray_parameter * velocity

        expected_length = (
            thickness
            / math.sqrt(1 - pv ** 2)
        )

        expected_lengths.append(
            expected_length
        )

    for calculated, expected in zip(
        ray.segment_lengths,
        expected_lengths
    ):
        assert abs(
            calculated - expected
        ) < 1e-9

def test_layered_ray_travel_time_matches_analytical_solution():
    source = Source(0, 0)

    thicknesses = [
        500,
        500,
        500,
    ]

    velocities = [
        2000,
        2500,
        3000,
    ]

    ray_parameter = 2e-4

    ray = layered_ray_from_parameter(
        source=source,
        thicknesses=thicknesses,
        velocities=velocities,
        ray_parameter=ray_parameter
    )

    numerical_time = layered_ray_travel_time(
        ray=ray,
        velocities=velocities
    )

    analytical_time = 0.0

    for thickness, velocity in zip(
        thicknesses,
        velocities
    ):
        pv = ray_parameter * velocity

        analytical_time += (
            thickness
            / (
                velocity
                * math.sqrt(1 - pv ** 2)
            )
        )

    assert abs(
        numerical_time - analytical_time
    ) < 1e-12

def test_layered_ray_from_offset_matches_known_parameter_ray():
    source = Source(0, 0)

    thicknesses = [
        500,
        500,
        500,
    ]

    velocities = [
        2000,
        2500,
        3000,
    ]

    known_ray_parameter = 2e-4

    target_offset = horizontal_offset_from_ray_parameter(
        thicknesses=thicknesses,
        velocities=velocities,
        ray_parameter=known_ray_parameter
    )

    expected_ray = layered_ray_from_parameter(
        source=source,
        thicknesses=thicknesses,
        velocities=velocities,
        ray_parameter=known_ray_parameter
    )

    calculated_ray = layered_ray_from_offset(
        source=source,
        thicknesses=thicknesses,
        velocities=velocities,
        target_offset=target_offset
    )

    assert len(calculated_ray.points) == len(
        expected_ray.points
    )

    for calculated, expected in zip(
        calculated_ray.points,
        expected_ray.points
    ):
        assert abs(
            calculated[0] - expected[0]
        ) < 1e-5

        assert abs(
            calculated[1] - expected[1]
        ) < 1e-12

def test_layered_parameters_from_earth_model():
    surface = Interface(
        "Surface",
        0,
        2000,
        HorizontalGeometry(0)
    )

    interface1 = Interface(
        "Interface 1",
        0,
        2000,
        HorizontalGeometry(500)
    )

    interface2 = Interface(
        "Interface 2",
        0,
        2000,
        HorizontalGeometry(1000)
    )

    bottom = Interface(
        "Bottom",
        0,
        2000,
        HorizontalGeometry(1500)
    )

    material1 = Material(
        2000,
        1000,
        2200
    )

    material2 = Material(
        2500,
        1250,
        2300
    )

    material3 = Material(
        3000,
        1500,
        2400
    )

    layer1 = Layer(
        "Layer 1",
        surface,
        interface1,
        material1
    )

    layer2 = Layer(
        "Layer 2",
        interface1,
        interface2,
        material2
    )

    layer3 = Layer(
        "Layer 3",
        interface2,
        bottom,
        material3
    )

    model = EarthModel([
        layer1,
        layer2,
        layer3,
    ])

    thicknesses, velocities = (
        layered_parameters_from_earth_model(
            earth_model=model,
            x=1000
        )
    )

    assert thicknesses == [
        500,
        500,
        500,
    ]

    assert velocities == [
        2000,
        2500,
        3000,
    ]
def test_layered_ray_from_earth_model_reaches_receiver():
    surface = Interface(
        "Surface",
        0,
        2000,
        HorizontalGeometry(0)
    )

    interface1 = Interface(
        "Interface 1",
        0,
        2000,
        HorizontalGeometry(500)
    )

    interface2 = Interface(
        "Interface 2",
        0,
        2000,
        HorizontalGeometry(1000)
    )

    bottom = Interface(
        "Bottom",
        0,
        2000,
        HorizontalGeometry(1500)
    )

    material1 = Material(
        2000,
        1000,
        2200
    )

    material2 = Material(
        2500,
        1250,
        2300
    )

    material3 = Material(
        3000,
        1500,
        2400
    )

    layer1 = Layer(
        "Layer 1",
        surface,
        interface1,
        material1
    )

    layer2 = Layer(
        "Layer 2",
        interface1,
        interface2,
        material2
    )

    layer3 = Layer(
        "Layer 3",
        interface2,
        bottom,
        material3
    )

    model = EarthModel([
        layer1,
        layer2,
        layer3,
    ])

    source = Source(0, 0)

    receiver = Receiver(
        900,
        1500
    )

    ray = layered_ray_from_earth_model(
        earth_model=model,
        source=source,
        receiver=receiver
    )

    assert len(ray.points) == 4
    assert len(ray.segments) == 3

    assert ray.points[0] == (
        source.x,
        source.z
    )

    assert abs(
        ray.points[-1][0] - receiver.x
    ) < 1e-5

    assert abs(
        ray.points[-1][1] - receiver.z
    ) < 1e-12

def test_layered_travel_time_from_earth_model():
    surface = Interface(
        "Surface",
        0,
        2000,
        HorizontalGeometry(0)
    )

    interface1 = Interface(
        "Interface 1",
        0,
        2000,
        HorizontalGeometry(500)
    )

    interface2 = Interface(
        "Interface 2",
        0,
        2000,
        HorizontalGeometry(1000)
    )

    bottom = Interface(
        "Bottom",
        0,
        2000,
        HorizontalGeometry(1500)
    )

    material1 = Material(
        2000,
        1000,
        2200
    )

    material2 = Material(
        2500,
        1250,
        2300
    )

    material3 = Material(
        3000,
        1500,
        2400
    )

    model = EarthModel([
        Layer(
            "Layer 1",
            surface,
            interface1,
            material1
        ),
        Layer(
            "Layer 2",
            interface1,
            interface2,
            material2
        ),
        Layer(
            "Layer 3",
            interface2,
            bottom,
            material3
        ),
    ])

    source = Source(0, 0)
    receiver = Receiver(900, 1500)

    integrated_time = (
        layered_travel_time_from_earth_model(
            earth_model=model,
            source=source,
            receiver=receiver
        )
    )

    ray = layered_ray_from_earth_model(
        earth_model=model,
        source=source,
        receiver=receiver
    )

    velocities = [
        2000,
        2500,
        3000,
    ]

    expected_time = layered_ray_travel_time(
        ray=ray,
        velocities=velocities
    )

    assert abs(
        integrated_time - expected_time
    ) < 1e-12

def test_layered_ray_from_earth_model_satisfies_snell_law():
    surface = Interface(
        "Surface",
        0,
        2000,
        HorizontalGeometry(0)
    )

    interface1 = Interface(
        "Interface 1",
        0,
        2000,
        HorizontalGeometry(500)
    )

    interface2 = Interface(
        "Interface 2",
        0,
        2000,
        HorizontalGeometry(1000)
    )

    bottom = Interface(
        "Bottom",
        0,
        2000,
        HorizontalGeometry(1500)
    )

    material1 = Material(
        2000,
        1000,
        2200
    )

    material2 = Material(
        2500,
        1250,
        2300
    )

    material3 = Material(
        3000,
        1500,
        2400
    )

    model = EarthModel([
        Layer(
            "Layer 1",
            surface,
            interface1,
            material1
        ),
        Layer(
            "Layer 2",
            interface1,
            interface2,
            material2
        ),
        Layer(
            "Layer 3",
            interface2,
            bottom,
            material3
        ),
    ])

    source = Source(0, 0)
    receiver = Receiver(900, 1500)

    ray = layered_ray_from_earth_model(
        earth_model=model,
        source=source,
        receiver=receiver
    )

    velocities = [
        2000,
        2500,
        3000,
    ]

    ray_parameters = []

    for segment, velocity in zip(
        ray.segments,
        velocities
    ):
        dx = (
            segment[1][0]
            - segment[0][0]
        )

        dz = (
            segment[1][1]
            - segment[0][1]
        )

        length = math.sqrt(
            dx ** 2 + dz ** 2
        )

        sin_theta = (
            dx / length
        )

        ray_parameter = (
            sin_theta / velocity
        )

        ray_parameters.append(
            ray_parameter
        )

    assert abs(
        ray_parameters[0]
        - ray_parameters[1]
    ) < 1e-12

    assert abs(
        ray_parameters[1]
        - ray_parameters[2]
    ) < 1e-12

