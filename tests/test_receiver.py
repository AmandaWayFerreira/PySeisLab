import pytest

from pyseislab.acquisition.receiver import Receiver


def test_receiver_creation():
    receiver = Receiver(1500, 0)

    assert receiver.x == 1500
    assert receiver.z == 0

def test_receiver_rejects_negative_depth():
    with pytest.raises(ValueError):
        Receiver(1500, -100)

def test_receiver_allows_negative_x():
    receiver = Receiver(-500, 0)

    assert receiver.x == -500
    assert receiver.z == 0            