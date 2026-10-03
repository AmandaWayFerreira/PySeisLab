from pyseislab.raytracing.layered import (
    layered_reflection_travel_time,
    nmo_reflection_time,
)


thicknesses = [
    500,
    500,
]

velocities = [
    2000,
    3000,
]

offsets = [
    0,
    250,
    500,
    750,
    1000,
    1500,
    2000,
]


print(
    f"{'Offset':>8}"
    f"{'Ray tracing':>16}"
    f"{'NMO':>16}"
    f"{'Diferença':>16}"
    f"{'Erro (%)':>12}"
)

print("-" * 68)


for offset in offsets:
    ray_time = layered_reflection_travel_time(
        thicknesses=thicknesses,
        velocities=velocities,
        offset=offset
    )

    nmo_time = nmo_reflection_time(
        thicknesses=thicknesses,
        velocities=velocities,
        offset=offset
    )

    difference = (
        ray_time - nmo_time
    )

    relative_error = (
        abs(difference)
        / ray_time
        * 100.0
    )

    print(
        f"{offset:8.0f}"
        f"{ray_time:16.8f}"
        f"{nmo_time:16.8f}"
        f"{difference:16.8f}"
        f"{relative_error:12.6f}"
    )