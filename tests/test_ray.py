from pyseislab.raytracing.ray import Ray
from pyseislab.synthetic.reflection_time import homogeneous_reflection_time


def test_ray_length():
    ray = Ray(
        points=[
            (250, 0),
            (1000, 1000),
            (1750, 0),
        ]
    )

    assert ray.length == 2500

def test_ray_travel_time_matches_analytical_solution():
    ray = Ray(
        points=[
            (250, 0),
            (1000, 1000),
            (1750, 0),
        ]
    )

    ray_time = ray.travel_time(
        velocity=2000
    )

    analytical_time = homogeneous_reflection_time(
        depth=1000,
        vp=2000,
        offset=1500
    )

    assert ray_time == 1.25
    assert analytical_time == 1.25
    assert ray_time == analytical_time 

def test_ray_segments():
    ray = Ray([
        (0, 0),
        (300, 500),
        (1000, 1000),
    ])

    expected_segments = [
        ((0, 0), (300, 500)),
        ((300, 500), (1000, 1000)),
    ]

    assert ray.segments == expected_segments

def test_ray_segment_lengths():
    ray = Ray([
        (0, 0),
        (3, 4),
        (9, 12),
    ])

    expected_lengths = [
        5.0,
        10.0,
    ]

    assert ray.segment_lengths == expected_lengths

def test_ray_length_equals_sum_of_segment_lengths():
    ray = Ray([
        (0, 0),
        (3, 4),
        (9, 12),
        (14, 24),
    ])

    total_from_segments = sum(
        ray.segment_lengths
    )

    assert abs(
        ray.length - total_from_segments
    ) < 1e-12