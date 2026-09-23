import pytest

from pyseislab.geology.geometry import HorizontalGeometry, InclinedGeometry
from pyseislab.geology.interface import Interface


def test_horizontal_interface():
    geometry = HorizontalGeometry(500)
    interface = Interface("Interface 1", 0, 2000, geometry)

    assert interface.name == "Interface 1"
    assert interface.xmin == 0
    assert interface.xmax == 2000
    assert interface.z(1000) == 500


def test_interface_rejects_invalid_domain():
    geometry = HorizontalGeometry(500)

    with pytest.raises(ValueError):
        Interface("Interface inválida", 2000, 1000, geometry)

def test_interface_rejects_x_outside_domain():
    geometry = HorizontalGeometry(500)
    interface = Interface("Interface 1", 0, 2000, geometry)

    with pytest.raises(ValueError):
        interface.z(2500)

def test_inclined_interface():
    geometry = InclinedGeometry(0, 500, 0.1)
    interface = Interface("Interface inclinada", 0, 2000, geometry)

    assert interface.z(0) == 500
    assert interface.z(1000) == 600
    assert interface.z(2000) == 700