import pytest

from pyseislab.synthetic.reflection_time import homogeneous_reflection_time


def test_zero_offset_reflection_time():
    time = homogeneous_reflection_time(
        depth=1000,
        vp=2000,
        offset=0
    )

    assert time == 1.0

def test_nonzero_offset_reflection_time():
    time = homogeneous_reflection_time(
        depth=1000,
        vp=2000,
        offset=1500
    )

    assert time == 1.25

def test_reflection_time_is_symmetric_in_offset():
    time_positive = homogeneous_reflection_time(
        depth=1000,
        vp=2000,
        offset=1500
    )

    time_negative = homogeneous_reflection_time(
        depth=1000,
        vp=2000,
        offset=-1500
    )

    assert time_positive == time_negative
    assert time_positive == 1.25

def test_reflection_time_rejects_zero_vp():
    with pytest.raises(ValueError):
        homogeneous_reflection_time(
            depth=1000,
            vp=0,
            offset=500
        )

def test_reflection_time_rejects_negative_vp():
    with pytest.raises(ValueError):
        homogeneous_reflection_time(
            depth=1000,
            vp=-2000,
            offset=500
        )

def test_reflection_time_rejects_negative_depth():
    with pytest.raises(ValueError):
        homogeneous_reflection_time(
            depth=-1000,
            vp=2000,
            offset=500
        )