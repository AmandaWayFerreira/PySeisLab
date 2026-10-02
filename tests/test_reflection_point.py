from pyseislab.acquisition.source import Source
from pyseislab.acquisition.receiver import Receiver
from pyseislab.raytracing.reflection_point import (
    find_horizontal_reflection_point, find_horizontal_reflection_point_golden,
)


def test_find_horizontal_reflection_point():
    source = Source(250, 0)
    receiver = Receiver(1750, 0)

    reflection_point = find_horizontal_reflection_point(
        source=source,
        receiver=receiver,
        depth=1000
    )

    assert reflection_point == (1000, 1000)

def test_reflection_point_with_coarse_sampling():
    source = Source(200, 0)
    receiver = Receiver(1701, 0)

    reflection_point = find_horizontal_reflection_point(
        source=source,
        receiver=receiver,
        depth=1000,
        num_samples=10
    )

    expected_x = (
        source.x + receiver.x
    ) / 2

    assert abs(
        reflection_point[0] - expected_x
    ) < 100

def test_golden_reflection_point_matches_analytical_solution():
    source = Source(200, 0)
    receiver = Receiver(1701, 0)

    reflection_point = find_horizontal_reflection_point_golden(
        source=source,
        receiver=receiver,
        depth=1000
    )

    expected_x = (
        source.x + receiver.x
    ) / 2

    assert abs(
        reflection_point[0] - expected_x
    ) < 1e-4

    assert reflection_point[1] == 1000