import pytest

from pyseislab.acquisition.source import Source


def test_source_creation():
    source = Source(1000, 0)

    assert source.x == 1000
    assert source.z == 0 

def test_source_rejects_negative_depth():
    with pytest.raises(ValueError):
        Source(1000, -100)

def test_source_allows_negative_x():
    source = Source(-500, 0)

    assert source.x == -500
    assert source.z == 0