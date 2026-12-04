import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.synthetic.vti_cmp import generate_mixed_vti_cmp

from pyseislab.processing.semblance import (
    windowed_semblance_panel,
    pick_semblance_maximum,
)


# ==========================================
# 1. Acquisition parameters
# ==========================================

dt = 0.001
time_axis = np.arange(1501) * dt
offsets = np.arange(0.0, 2025.0, 25.0)

t0 = 0.9
frequency = 25.0

vnmo_theoretical = np.sqrt(5e6)


# ==========================================
# 2. Model M1
# ==========================================

material = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.0,
    delta=0.0,
)

cmp = generate_mixed_vti_cmp(
    offsets=offsets,
    time_axis=time_axis,
    iso_thickness=500.0,
    iso_velocity=2000.0,
    vti_thickness=500.0,
    vti_material=material,
    frequency=frequency,
)

traces = cmp.T


# ==========================================
# 3. Scan parameters
# ==========================================

scan_times = np.linspace(
    0.8,
    1.0,
    101,
)

velocities = np.arange(
    2100.0,
    2405.0,
    5.0,
)

half_windows = [0, 5, 10, 20, 30, 40]

results = []

fig, axes = plt.subplots(
    2, 3,
    figsize=(16, 10),
    sharex=True,
    sharey=True,
    constrained_layout=True,
)


# ==========================================
# 4. Window sensitivity analysis
# ==========================================

for ax, half_window in zip(
    axes.flat,
    half_windows,
):

    print(
        f"\nCalculating half_window = "
        f"{half_window}...",
        flush=True,
    )

    panel = np.asarray(
        windowed_semblance_panel(
            traces=traces,
            offsets=offsets,
            times=scan_times,
            velocities=velocities,
            dt=dt,
            half_window=half_window,
        )
    )

    assert np.all(np.isfinite(panel))
    assert np.min(panel) >= -1e-10
    assert np.max(panel) <= 1.0 + 1e-10

    picked_time, picked_velocity, maximum = (
        pick_semblance_maximum(
            panel=panel,
            times=scan_times,
            velocities=velocities,
        )
    )

        # Fixed zero-offset time analysis

    time_index = np.argmin(
        np.abs(scan_times - t0)
    )

    fixed_curve = panel[time_index, :]

    fixed_index = np.argmax(fixed_curve)

    fixed_velocity = velocities[fixed_index]

    fixed_semblance = fixed_curve[fixed_index]

    fixed_relative_error = (
        100.0
        * abs(fixed_velocity - vnmo_theoretical)
        / vnmo_theoretical
    )

    print("\nFIXED ZERO-OFFSET TIME")

    print(f"Fixed time: {t0:.6f} s")

    print(
        f"Fixed velocity: "
        f"{fixed_velocity:.3f} m/s"
    )

    print(
        f"Fixed semblance: "
        f"{fixed_semblance:.6f}"
    )

    print(
        f"Fixed velocity error: "
        f"{fixed_relative_error:.6f} %"
    )

    print("\nFREE SEARCH")

    time_error = (
        picked_time - t0
    ) * 1000.0

    velocity_error = (
        100.0
        * abs(picked_velocity - vnmo_theoretical)
        / vnmo_theoretical
    )

    results.append({
        "window_samples": 2 * half_window + 1,
        "window_ms": 2 * half_window * dt * 1000,
        "picked_time": picked_time,
        "picked_velocity": picked_velocity,
        "semblance": maximum,
        "time_error_ms": time_error,
        "velocity_error_percent": velocity_error,
    })

    print(f"Window samples: {2 * half_window + 1}")
    print(f"Picked time: {picked_time:.6f} s")
    print(f"Picked velocity: {picked_velocity:.3f} m/s")
    print(f"Maximum semblance: {maximum:.6f}")
    print(f"Time error: {time_error:.3f} ms")
    print(f"Velocity error: {velocity_error:.6f} %")

    if (
        picked_time in (scan_times[0], scan_times[-1])
        or picked_velocity in (velocities[0], velocities[-1])
    ):
        print("WARNING: Maximum on search boundary.")

    image = ax.imshow(
        panel,
        extent=[
            velocities[0] - 2.5,
            velocities[-1] + 2.5,
            scan_times[-1] + 0.001,
            scan_times[0] - 0.001,
        ],
        aspect="auto",
        cmap="jet",
        vmin=0.0,
        vmax=1.0,
    )

    ax.scatter(
        vnmo_theoretical,
        t0,
        marker="x",
        color="white",
        s=80,
        linewidths=2,
    )

    ax.scatter(
        picked_velocity,
        picked_time,
        marker="o",
        facecolors="none",
        edgecolors="black",
        s=100,
        linewidths=2,
    )

    ax.set_title(
        f"Window: {2 * half_window} ms"
    )

    ax.set_xlabel("NMO velocity (m/s)")
    ax.set_ylabel("Zero-offset time (s)")


# ==========================================
# 5. Save results
# ==========================================

fig.colorbar(
    image,
    ax=axes.ravel().tolist(),
    label="Semblance",
)

fig.suptitle(
    "Semblance Window Sensitivity - Model M1"
)

output_dir = Path(
    "experiments/results/semblance"
)

output_dir.mkdir(
    parents=True,
    exist_ok=True,
)

fig.savefig(
    output_dir / "window_sensitivity_m1.png",
    dpi=300,
    bbox_inches="tight",
)

plt.show()