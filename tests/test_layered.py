import math

from pyseislab.elastic.material import Material
from pyseislab.geology.geometry import HorizontalGeometry
from pyseislab.geology.interface import Interface
from pyseislab.geology.layer import Layer
from pyseislab.geology.earth_model import EarthModel
from pyseislab.acquisition.source import Source
from pyseislab.acquisition.receiver import Receiver
from pyseislab.acquisition.cmp_acquisition import CMPAcquisition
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
    layered_reflection_travel_time,
    rms_velocity,
    nmo_reflection_time, 
    layered_reflection_curve,
    layered_reflection_times_from_cmp_gather,
    layered_reflection_times_from_earth_model_and_cmp,
    internal_reflection_times_from_earth_model,
)

from pyseislab.synthetic.reflection_time import (
    homogeneous_reflection_time,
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
def test_single_layer_reflection_matches_analytical_hyperbola():
    thicknesses = [
        1000,
    ]

    velocities = [
        2000,
    ]

    offset = 1000

    numerical_time = layered_reflection_travel_time(
        thicknesses=thicknesses,
        velocities=velocities,
        offset=offset
    )

    h = thicknesses[0]
    velocity = velocities[0]

    zero_offset_time = (
        2.0 * h / velocity
    )

    analytical_time = math.sqrt(
        zero_offset_time ** 2
        + offset ** 2 / velocity ** 2
    )

    assert abs(
        numerical_time - analytical_time
    ) < 1e-10

def test_single_layer_zero_offset_reflection_time():
    thicknesses = [
        1000,
    ]

    velocities = [
        2000,
    ]

    offset = 0

    calculated_time = layered_reflection_travel_time(
        thicknesses=thicknesses,
        velocities=velocities,
        offset=offset
    )

    expected_time = (
        2.0
        * thicknesses[0]
        / velocities[0]
    )

    assert abs(
        calculated_time - expected_time
    ) < 1e-12

def test_rms_velocity_two_layers():
    thicknesses = [
        500,
        500,
    ]

    velocities = [
        2000,
        3000,
    ]

    calculated_rms = rms_velocity(
        thicknesses=thicknesses,
        velocities=velocities
    )

    dt1 = (
        thicknesses[0]
        / velocities[0]
    )

    dt2 = (
        thicknesses[1]
        / velocities[1]
    )

    expected_rms = math.sqrt(
        (
            velocities[0] ** 2 * dt1
            + velocities[1] ** 2 * dt2
        )
        / (dt1 + dt2)
    )

    assert abs(
        calculated_rms - expected_rms
    ) < 1e-10

def test_nmo_reflection_time_two_layers():
    thicknesses = [
        500,
        500,
    ]

    velocities = [
        2000,
        3000,
    ]

    offset = 500

    calculated_time = nmo_reflection_time(
        thicknesses=thicknesses,
        velocities=velocities,
        offset=offset
    )

    dt1 = (
        thicknesses[0]
        / velocities[0]
    )

    dt2 = (
        thicknesses[1]
        / velocities[1]
    )

    zero_offset_time = (
        2.0 * (dt1 + dt2)
    )

    expected_vrms = math.sqrt(
        (
            velocities[0] ** 2 * dt1
            + velocities[1] ** 2 * dt2
        )
        / (dt1 + dt2)
    )

    expected_time = math.sqrt(
        zero_offset_time ** 2
        + offset ** 2 / expected_vrms ** 2
    )

    assert abs(
        calculated_time - expected_time
    ) < 1e-12

def test_ray_tracing_and_nmo_match_at_zero_offset():
    thicknesses = [
        500,
        500,
    ]

    velocities = [
        2000,
        3000,
    ]

    offset = 0

    ray_time = layered_reflection_travel_time(
        thicknesses=thicknesses,
        velocities=velocities,
        offset=offset
    )

    nmo_time = nmo_reflection_time(
        thicknesses=thicknesses,
        velocities=velocities,
        offset=offset
    )

    expected_t0 = 2.0 * (
        thicknesses[0] / velocities[0]
        + thicknesses[1] / velocities[1]
    )

    assert abs(
        ray_time - expected_t0
    ) < 1e-12

    assert abs(
        nmo_time - expected_t0
    ) < 1e-12

    assert abs(
        ray_time - nmo_time
    ) < 1e-12

def test_layered_reflection_curve_matches_individual_times():
    thicknesses = [
        500,
        500,
    ]

    velocities = [
        2000,
        3000,
    ]

    offsets = [
        0,
        250,
        500,
        750,
        1000,
    ]

    curve_times = layered_reflection_curve(
        thicknesses=thicknesses,
        velocities=velocities,
        offsets=offsets
    )

    assert len(curve_times) == len(offsets)

    for offset, curve_time in zip(
        offsets,
        curve_times
    ):
        expected_time = layered_reflection_travel_time(
            thicknesses=thicknesses,
            velocities=velocities,
            offset=offset
        )

        assert abs(
            curve_time - expected_time
        ) < 1e-12

def test_layered_reflection_times_from_cmp_gather():
    acquisition = CMPAcquisition(
        midpoint=1000,
        offsets=[
            0,
            250,
            500,
            750,
            1000,
        ]
    )

    gather = acquisition.create_gather()

    thicknesses = [
        500,
        500,
    ]

    velocities = [
        2000,
        3000,
    ]

    calculated_times = (
        layered_reflection_times_from_cmp_gather(
            cmp_gather=gather,
            thicknesses=thicknesses,
            velocities=velocities
        )
    )

    assert len(calculated_times) == len(
        gather.pairs
    )

    for pair, calculated_time in zip(
        gather.pairs,
        calculated_times
    ):
        expected_time = (
            layered_reflection_travel_time(
                thicknesses=thicknesses,
                velocities=velocities,
                offset=pair.offset
            )
        )

        assert abs(
            calculated_time - expected_time
        ) < 1e-12

def test_layered_reflection_times_from_earth_model_and_cmp():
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

    bottom = Interface(
        "Bottom",
        0,
        2000,
        HorizontalGeometry(1000)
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
            bottom,
            material2
        ),
    ])

    acquisition = CMPAcquisition(
        midpoint=1000,
        offsets=[
            0,
            250,
            500,
            750,
            1000,
        ]
    )

    gather = acquisition.create_gather()

    calculated_times = (
        layered_reflection_times_from_earth_model_and_cmp(
            earth_model=model,
            cmp_gather=gather
        )
    )

    assert len(calculated_times) == len(
        gather.pairs
    )

    thicknesses = [
        500,
        500,
    ]

    velocities = [
        2000,
        3000,
    ]

    for pair, calculated_time in zip(
        gather.pairs,
        calculated_times
    ):
        expected_time = (
            layered_reflection_travel_time(
                thicknesses=thicknesses,
                velocities=velocities,
                offset=pair.offset
            )
        )

        assert abs(
            calculated_time - expected_time
        ) < 1e-12

def test_layered_reflection_matches_homogeneous_solver():
    thicknesses = [
        1000,
    ]

    velocities = [
        2000,
    ]

    offsets = [
        0,
        250,
        500,
        750,
        1000,
        1500,
        2000,
    ]

    for offset in offsets:
        layered_time = (
            layered_reflection_travel_time(
                thicknesses=thicknesses,
                velocities=velocities,
                offset=offset
            )
        )

        analytical_time = (
            homogeneous_reflection_time(
                depth=1000,
                vp=2000,
                offset=offset
            )
        )

        assert abs(
            layered_time - analytical_time
        ) < 1e-10

def test_internal_reflection_times_from_earth_model():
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

    offset = 1000

    calculated_times = (
        internal_reflection_times_from_earth_model(
            earth_model=model,
            offset=offset,
            x=1000
        )
    )

    expected_t1 = (
        layered_reflection_travel_time(
            thicknesses=[500],
            velocities=[2000],
            offset=offset
        )
    )

    expected_t2 = (
        layered_reflection_travel_time(
            thicknesses=[500, 500],
            velocities=[2000, 2500],
            offset=offset
        )
    )

    assert len(calculated_times) == 2

    assert abs(
        calculated_times[0] - expected_t1
    ) < 1e-12

    assert abs(
        calculated_times[1] - expected_t2
    ) < 1e-12