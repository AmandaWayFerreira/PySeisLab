import pytest


from pyseislab.geology.geometry import HorizontalGeometry, InclinedGeometry
from pyseislab.geology.interface import Interface
from pyseislab.geology.layer import Layer
from pyseislab.elastic.material import Material

def test_horizontal_layer_creation():
    top = Interface("Topo", 0, 2000, HorizontalGeometry(0))
    bottom = Interface("Base", 0, 2000, HorizontalGeometry(500))
    material = Material(2000, 1000, 2200)

    layer = Layer("Camada 1", top, bottom, material)

    assert layer.name == "Camada 1"
    assert layer.top is top
    assert layer.bottom is bottom
    assert layer.material is material
    assert layer.xmin == 0
    assert layer.xmax == 2000

def test_horizontal_layer_thickness():
    top = Interface("Topo", 0, 2000, HorizontalGeometry(0))
    bottom = Interface("Base", 0, 2000, HorizontalGeometry(500))
    material = Material(2000, 1000, 2200)

    layer = Layer("Camada 1", top, bottom, material)

    assert layer.thickness(0) == 500
    assert layer.thickness(1000) == 500
    assert layer.thickness(2000) == 500


def test_inclined_layer_thickness():
    top = Interface("Topo", 0, 2000, HorizontalGeometry(0))
    bottom = Interface("Base", 0, 2000, InclinedGeometry(0, 500, 0.1))
    material = Material(2000, 1000, 2200)

    layer = Layer("Camada 1", top, bottom, material)

    assert layer.thickness(0) == 500
    assert layer.thickness(1000) == 600
    assert layer.thickness(2000) == 700

def test_layer_common_domain():
    top = Interface("Topo", 0, 2000, HorizontalGeometry(0))
    bottom = Interface("Base", 500, 2500, HorizontalGeometry(500))
    material = Material(2000, 1000, 2200)

    layer = Layer("Camada 1", top, bottom, material)

    assert layer.xmin == 500
    assert layer.xmax == 2000


def test_layer_rejects_interfaces_without_common_domain():
    top = Interface("Topo", 0, 1000, HorizontalGeometry(0))
    bottom = Interface("Base", 1500, 2500, HorizontalGeometry(500))
    material = Material(2000, 1000, 2200)

    with pytest.raises(ValueError):
        Layer("Camada 1", top, bottom, material)

def test_layer_rejects_negative_thickness():
    top = Interface("Topo", 0, 2000, HorizontalGeometry(500))
    bottom = Interface("Base", 0, 2000, HorizontalGeometry(300))
    material = Material(2000, 1000, 2200)

    with pytest.raises(ValueError):
        Layer("Camada 1", top, bottom, material)        


def test_layer_rejects_crossing_interfaces():
    top = Interface("Topo", 0, 2000, HorizontalGeometry(500))
    bottom = Interface(
        "Base",
        0,
        2000,
        InclinedGeometry(0, 1000, -0.4),
    )
    material = Material(2000, 1000, 2200)

    with pytest.raises(ValueError):
        Layer("Camada 1", top, bottom, material)


def test_layer_contains_point():
    top = Interface("Topo", 0, 2000, HorizontalGeometry(0))
    bottom = Interface("Base", 0, 2000, HorizontalGeometry(500))
    material = Material(2000, 1000, 2200)

    layer = Layer("Camada 1", top, bottom, material)

    assert layer.contains(1000, 250) is True

def test_layer_does_not_contain_point_outside():
    top = Interface("Topo", 0, 2000, HorizontalGeometry(0))
    bottom = Interface("Base", 0, 2000, HorizontalGeometry(500))
    material = Material(2000, 1000, 2200)

    layer = Layer("Camada 1", top, bottom, material)

    assert layer.contains(1000, 700) is False    

def test_layer_boundary_convention():
    top = Interface("Topo", 0, 2000, HorizontalGeometry(0))
    bottom = Interface("Base", 0, 2000, HorizontalGeometry(500))
    material = Material(2000, 1000, 2200)

    layer = Layer("Camada 1", top, bottom, material)

    assert layer.contains(1000, 0) is True
    assert layer.contains(1000, 500) is False

