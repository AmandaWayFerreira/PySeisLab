import math

from pyseislab.acquisition.source import Source
from pyseislab.acquisition.pair import SourceReceiverPair
from pyseislab.raytracing.ray import Ray
from pyseislab.acquisition.receiver import Receiver
from pyseislab.geology.geometry import InclinedGeometry
from pyseislab.elastic.material import Material
from pyseislab.geology.interface import Interface
from pyseislab.geology.layer import Layer
from pyseislab.geology.earth_model import EarthModel
from pyseislab.raytracing.inclined_reflection import (
    inclined_reflection_path_length,
    find_inclined_reflection_point,
    inclined_interface_normal,
    angle_with_normal,
    numerical_inclined_reflection_ray,
    first_inclined_reflector_ray,
    first_inclined_reflector_travel_time,
    reflect_point_across_inclined_interface,
    inclined_reflection_travel_time_image,
)
from pyseislab.raytracing.horizontal_reflection import (numerical_first_reflector_travel_time,
                                                        )
from pyseislab.geology.geometry import (HorizontalGeometry,InclinedGeometry)

def test_inclined_reflection_path_length():
    source = Source(0, 0)
    receiver = Receiver(1000, 0)

    geometry = InclinedGeometry(
        x0=0,
        z0=500,
        slope=0.1
    )

    length = inclined_reflection_path_length(
        source=source,
        receiver=receiver,
        geometry=geometry,
        x=500
    )

    reflection_z = 550

    expected_length = (
        math.sqrt(
            500**2 + 550**2
        )
        +
        math.sqrt(
            500**2 + 550**2
        )
    )

    assert abs(
        length - expected_length
    ) < 1e-9

def test_find_inclined_reflection_point():
    source = Source(0, 0)
    receiver = Receiver(1000, 0)

    geometry = InclinedGeometry(
        x0=0,
        z0=500,
        slope=0.1
    )

    reflection_point = find_inclined_reflection_point(
        source=source,
        receiver=receiver,
        geometry=geometry,
        xmin=0,
        xmax=1000
    )

    reflection_x, reflection_z = reflection_point

    midpoint = (
        source.x + receiver.x
    ) / 2

    assert 0 < reflection_x < 1000

    assert abs(
        reflection_z - geometry.z(reflection_x)
    ) < 1e-9

    assert abs(
        reflection_x - midpoint
    ) > 1.0

def test_inclined_interface_normal():
    geometry = InclinedGeometry(
        x0=0,
        z0=500,
        slope=0.1
    )

    normal = inclined_interface_normal(
        geometry
    )

    nx, nz = normal

    # Vetor tangente à interface
    tx = 1.0
    tz = geometry.slope

    # Verifica se a normal possui módulo 1
    normal_length = math.sqrt(
        nx ** 2 + nz ** 2
    )

    assert abs(
        normal_length - 1.0
    ) < 1e-12

    # Verifica se normal e tangente são perpendiculares
    dot_product = (
        nx * tx
        + nz * tz
    )

    assert abs(
        dot_product
    ) < 1e-12

def test_inclined_reflection_obeys_law_of_reflection():
    source = Source(0, 0)
    receiver = Receiver(1000, 0)

    geometry = InclinedGeometry(
        x0=0,
        z0=500,
        slope=0.1
    )

    reflection_x, reflection_z = find_inclined_reflection_point(
        source=source,
        receiver=receiver,
        geometry=geometry,
        xmin=0,
        xmax=1000
    )

    normal = inclined_interface_normal(
        geometry
    )

    incident_vector = (
        reflection_x - source.x,
        reflection_z - source.z
    )

    reflected_vector = (
        receiver.x - reflection_x,
        receiver.z - reflection_z
    )

    incidence_angle = angle_with_normal(
        incident_vector,
        normal
    )

    reflection_angle = angle_with_normal(
        reflected_vector,
        normal
    )

    assert abs(
        incidence_angle - reflection_angle
    ) < 1e-6

def test_numerical_inclined_reflection_ray():
    source = Source(0, 0)
    receiver = Receiver(1000, 0)

    pair = SourceReceiverPair(
        source,
        receiver
    )

    geometry = InclinedGeometry(
        x0=0,
        z0=500,
        slope=0.1
    )

    expected_reflection_point = find_inclined_reflection_point(
        source=source,
        receiver=receiver,
        geometry=geometry,
        xmin=0,
        xmax=1000
    )

    ray = numerical_inclined_reflection_ray(
        pair=pair,
        geometry=geometry,
        xmin=0,
        xmax=1000
    )

    assert isinstance(ray, Ray)

    assert ray.points[0] == (0, 0)
    assert ray.points[2] == (1000, 0)

    assert abs(
        ray.points[1][0]
        - expected_reflection_point[0]
    ) < 1e-9

    assert abs(
        ray.points[1][1]
        - expected_reflection_point[1]
    ) < 1e-9

def test_first_inclined_reflector_ray_from_earth_model():
    top = Interface(
        "Top",
        0,
        1000,
        InclinedGeometry(
            x0=0,
            z0=0,
            slope=0.0
        )
    )

    bottom = Interface(
        "Inclined Reflector",
        0,
        1000,
        InclinedGeometry(
            x0=0,
            z0=500,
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

    source = Source(0, 0)
    receiver = Receiver(1000, 0)

    pair = SourceReceiverPair(
        source,
        receiver
    )

    ray = first_inclined_reflector_ray(
        earth_model=model,
        pair=pair
    )

    expected_point = find_inclined_reflection_point(
        source=source,
        receiver=receiver,
        geometry=bottom.geometry,
        xmin=bottom.xmin,
        xmax=bottom.xmax
    )

    assert isinstance(ray, Ray)

    assert ray.points[0] == (0, 0)
    assert ray.points[2] == (1000, 0)

    assert abs(
        ray.points[1][0] - expected_point[0]
    ) < 1e-9

    assert abs(
        ray.points[1][1] - expected_point[1]
    ) < 1e-9

def test_first_inclined_reflector_travel_time():
    top = Interface(
        "Top",
        0,
        1000,
        InclinedGeometry(
            x0=0,
            z0=0,
            slope=0.0
        )
    )

    bottom = Interface(
        "Inclined Reflector",
        0,
        1000,
        InclinedGeometry(
            x0=0,
            z0=500,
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

    source = Source(0, 0)
    receiver = Receiver(1000, 0)

    pair = SourceReceiverPair(
        source,
        receiver
    )

    ray = first_inclined_reflector_ray(
        earth_model=model,
        pair=pair
    )

    travel_time = first_inclined_reflector_travel_time(
        earth_model=model,
        pair=pair
    )

    expected_time = ray.length / material.vp

    assert abs(
        travel_time - expected_time
    ) < 1e-12

def test_reflect_point_across_horizontal_interface():
    geometry = InclinedGeometry(
        x0=0,
        z0=500,
        slope=0.0
    )

    reflected_point = reflect_point_across_inclined_interface(
        x=1000,
        z=0,
        geometry=geometry
    )

    assert abs(
        reflected_point[0] - 1000
    ) < 1e-12

    assert abs(
        reflected_point[1] - 1000
    ) < 1e-12

def test_reflected_point_has_same_distance_to_inclined_interface():
    geometry = InclinedGeometry(
        x0=0,
        z0=500,
        slope=0.1
    )

    x = 1000
    z = 0

    reflected_x, reflected_z = (
        reflect_point_across_inclined_interface(
            x=x,
            z=z,
            geometry=geometry
        )
    )

    # Forma geral da reta:
    # a*x + b*z + c = 0
    a = geometry.slope
    b = -1.0
    c = geometry.z0 - geometry.slope * geometry.x0

    denominator = math.sqrt(
        a ** 2 + b ** 2
    )

    original_distance = abs(
        a * x
        + b * z
        + c
    ) / denominator

    reflected_distance = abs(
        a * reflected_x
        + b * reflected_z
        + c
    ) / denominator

    assert abs(
        original_distance - reflected_distance
    ) < 1e-9

def test_fermat_travel_time_matches_image_method():
    top = Interface(
        "Top",
        0,
        1000,
        InclinedGeometry(
            x0=0,
            z0=0,
            slope=0.0
        )
    )

    bottom = Interface(
        "Inclined Reflector",
        0,
        1000,
        InclinedGeometry(
            x0=0,
            z0=500,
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

    source = Source(0, 0)
    receiver = Receiver(1000, 0)

    pair = SourceReceiverPair(
        source,
        receiver
    )

    fermat_time = first_inclined_reflector_travel_time(
        earth_model=model,
        pair=pair
    )

    image_time = inclined_reflection_travel_time_image(
        source=source,
        receiver=receiver,
        geometry=bottom.geometry,
        velocity=material.vp
    )

    assert abs(
        fermat_time - image_time
    ) < 1e-9

def test_inclined_solver_reduces_to_horizontal_case():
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

    inclined_time = first_inclined_reflector_travel_time(
        earth_model=model,
        pair=pair
    )

    horizontal_time = numerical_first_reflector_travel_time(
        earth_model=model,
        pair=pair
    )

    assert abs(
        inclined_time - horizontal_time
    ) < 1e-9