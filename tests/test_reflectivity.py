
from pyseislab.elastic.material import Material
from pyseislab.geology.geometry import HorizontalGeometry
from pyseislab.geology.interface import Interface
from pyseislab.geology.layer import Layer
from pyseislab.geology.earth_model import EarthModel

from pyseislab.synthetic.reflectivity import (
    acoustic_impedance,
    normal_incidence_reflection_coefficient,
    reflection_coefficient_from_materials,
    reflection_coefficients_from_earth_model,
)


def test_acoustic_impedance():
    vp = 2000
    density = 2200

    impedance = acoustic_impedance(
        vp=vp,
        density=density
    )

    expected_impedance = 4_400_000

    assert abs(
        impedance - expected_impedance
    ) < 1e-12

def test_normal_incidence_reflection_coefficient():
    vp1 = 2000
    density1 = 2200

    vp2 = 3000
    density2 = 2400

    coefficient = (
        normal_incidence_reflection_coefficient(
            vp1=vp1,
            density1=density1,
            vp2=vp2,
            density2=density2
        )
    )

    impedance1 = (
        density1 * vp1
    )

    impedance2 = (
        density2 * vp2
    )

    expected_coefficient = (
        impedance2 - impedance1
    ) / (
        impedance2 + impedance1
    )

    assert abs(
        coefficient - expected_coefficient
    ) < 1e-12

def test_reflection_coefficient_from_materials():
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

    calculated_coefficient = (
        reflection_coefficient_from_materials(
            material1=material1,
            material2=material2
        )
    )

    impedance1 = (
        material1.vp
        * material1.rho
    )

    impedance2 = (
        material2.vp
        * material2.rho
    )

    expected_coefficient = (
        impedance2 - impedance1
    ) / (
        impedance2 + impedance1
    )

    assert abs(
        calculated_coefficient
        - expected_coefficient
    ) < 1e-12

def test_reflection_coefficients_from_earth_model():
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

    coefficients = (
        reflection_coefficients_from_earth_model(
            earth_model=model
        )
    )

    expected_r1 = (
        reflection_coefficient_from_materials(
            material1=material1,
            material2=material2
        )
    )

    expected_r2 = (
        reflection_coefficient_from_materials(
            material1=material2,
            material2=material3
        )
    )

    assert len(coefficients) == 2

    assert abs(
        coefficients[0] - expected_r1
    ) < 1e-12

    assert abs(
        coefficients[1] - expected_r2
    ) < 1e-12