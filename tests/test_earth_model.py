import pytest

from pyseislab.geology.geometry import HorizontalGeometry
from pyseislab.geology.interface import Interface
from pyseislab.geology.layer import Layer
from pyseislab.geology.earth_model import EarthModel
from pyseislab.elastic.material import Material


def test_earth_model_creation():
    A = Interface("A", 0, 2000, HorizontalGeometry(0))
    B = Interface("B", 0, 2000, HorizontalGeometry(500))
    C = Interface("C", 0, 2000, HorizontalGeometry(1000))

    m1 = Material(2000, 1000, 2200)
    m2 = Material(2500, 1200, 2300)

    layer1 = Layer("Camada 1", A, B, m1)
    layer2 = Layer("Camada 2", B, C, m2)

    model = EarthModel([layer1, layer2])

    assert len(model.layers) == 2
    assert model.layers[0] is layer1
    assert model.layers[1] is layer2    

def test_earth_model_rejects_empty_model():
    with pytest.raises(ValueError):
        EarthModel([])    

def test_earth_model_rejects_unshared_interface():
    A = Interface("A", 0, 2000, HorizontalGeometry(0))
    B1 = Interface("B1", 0, 2000, HorizontalGeometry(500))
    B2 = Interface("B2", 0, 2000, HorizontalGeometry(500))
    C = Interface("C", 0, 2000, HorizontalGeometry(1000))

    m1 = Material(2000, 1000, 2200)
    m2 = Material(2500, 1200, 2300)

    layer1 = Layer("Camada 1", A, B1, m1)
    layer2 = Layer("Camada 2", B2, C, m2)

    with pytest.raises(ValueError):
        EarthModel([layer1, layer2])        

def test_earth_model_common_domain():
    A = Interface("A", 0, 2000, HorizontalGeometry(0))
    B = Interface("B", 500, 2000, HorizontalGeometry(500))
    C = Interface("C", 500, 2500, HorizontalGeometry(1000))

    m1 = Material(2000, 1000, 2200)
    m2 = Material(2500, 1200, 2300)

    layer1 = Layer("Camada 1", A, B, m1)
    layer2 = Layer("Camada 2", B, C, m2)

    model = EarthModel([layer1, layer2])

    assert model.xmin == 500
    assert model.xmax == 2000      

def test_earth_model_rejects_no_global_common_domain():
    A = Interface("A", 0, 1000, HorizontalGeometry(0))
    B = Interface("B", 500, 1000, HorizontalGeometry(500))
    C = Interface("C", 500, 1500, HorizontalGeometry(1000))
    D = Interface("D", 1200, 2000, HorizontalGeometry(1500))

    material = Material(2000, 1000, 2200)

    layer1 = Layer("Camada 1", A, B, material)
    layer2 = Layer("Camada 2", B, C, material)
    layer3 = Layer("Camada 3", C, D, material)

    with pytest.raises(ValueError):
        EarthModel([layer1, layer2, layer3]) 

def test_find_layer():
    A = Interface("A", 0, 2000, HorizontalGeometry(0))
    B = Interface("B", 0, 2000, HorizontalGeometry(500))
    C = Interface("C", 0, 2000, HorizontalGeometry(1000))

    m1 = Material(2000, 1000, 2200)
    m2 = Material(2500, 1200, 2300)

    layer1 = Layer("Camada 1", A, B, m1)
    layer2 = Layer("Camada 2", B, C, m2)

    model = EarthModel([layer1, layer2])

    result = model.find_layer(1000, 750)

    assert result is layer2         

def test_find_layer_outside_model():
    A = Interface("A", 0, 2000, HorizontalGeometry(0))
    B = Interface("B", 0, 2000, HorizontalGeometry(500))
    C = Interface("C", 0, 2000, HorizontalGeometry(1000))

    m1 = Material(2000, 1000, 2200)
    m2 = Material(2500, 1200, 2300)

    layer1 = Layer("Camada 1", A, B, m1)
    layer2 = Layer("Camada 2", B, C, m2)

    model = EarthModel([layer1, layer2])

    result = model.find_layer(1000, 1200)

    assert result is None    

def test_find_layer_on_interface():
    A = Interface("A", 0, 2000, HorizontalGeometry(0))
    B = Interface("B", 0, 2000, HorizontalGeometry(500))
    C = Interface("C", 0, 2000, HorizontalGeometry(1000))

    m1 = Material(2000, 1000, 2200)
    m2 = Material(2500, 1200, 2300)

    layer1 = Layer("Camada 1", A, B, m1)
    layer2 = Layer("Camada 2", B, C, m2)

    model = EarthModel([layer1, layer2])

    result = model.find_layer(1000, 500)

    assert result is layer2    



def test_material_at():
    A = Interface("A", 0, 2000, HorizontalGeometry(0))
    B = Interface("B", 0, 2000, HorizontalGeometry(500))
    C = Interface("C", 0, 2000, HorizontalGeometry(1000))

    m1 = Material(2000, 1000, 2200)
    m2 = Material(2500, 1200, 2300)

    layer1 = Layer("Camada 1", A, B, m1)
    layer2 = Layer("Camada 2", B, C, m2)

    model = EarthModel([layer1, layer2])

    material = model.material_at(1000, 750)

    assert material is m2   

#testando pontos fora do modelo, ou seja, acima da primeira camada e abaixo da última camada

def test_material_at_outside_model():
    A = Interface("A", 0, 2000, HorizontalGeometry(0))
    B = Interface("B", 0, 2000, HorizontalGeometry(500))
    C = Interface("C", 0, 2000, HorizontalGeometry(1000))

    m1 = Material(2000, 1000, 2200)
    m2 = Material(2500, 1200, 2300)

    layer1 = Layer("Camada 1", A, B, m1)
    layer2 = Layer("Camada 2", B, C, m2)

    model = EarthModel([layer1, layer2])

    material = model.material_at(1000, 1200)

    assert material is None