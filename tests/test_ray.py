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