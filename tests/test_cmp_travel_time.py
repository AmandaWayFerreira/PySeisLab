from pyseislab.acquisition.cmp_acquisition import CMPAcquisition
from pyseislab.synthetic.cmp_travel_time import homogeneous_cmp_travel_times


def test_homogeneous_cmp_travel_times():
    acquisition = CMPAcquisition(
        midpoint=1000,
        offsets=[0, 1500]
    )

    gather = acquisition.create_gather()

    times = homogeneous_cmp_travel_times(
        gather=gather,
        depth=1000,
        vp=2000
    )

    assert times == [1.0, 1.25]

def test_cmp_travel_times_increase_with_offset():
    acquisition = CMPAcquisition(
        midpoint=1000,
        offsets=[0, 500, 1000, 1500]
    )

    gather = acquisition.create_gather()

    times = homogeneous_cmp_travel_times(
        gather=gather,
        depth=1000,
        vp=2000
    )

    assert times[0] < times[1]
    assert times[1] < times[2]
    assert times[2] < times[3]