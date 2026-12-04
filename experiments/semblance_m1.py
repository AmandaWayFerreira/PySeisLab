import numpy as np
import matplotlib.pyplot as plt

from pathlib import Path

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.synthetic.vti_cmp import generate_mixed_vti_cmp


# ==========================================
# 1. Acquisition parameters
# ==========================================

dt = 0.001
tmax = 1.5

time_axis = np.arange(1501) * dt
offsets = np.arange(0.0, 2025.0, 25.0)

frequency = 25.0


# ==========================================
# 2. Geological model M1
# ==========================================

material = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.0,
    delta=0.0,
)


# ==========================================
# 3. Synthetic CMP
# ==========================================

cmp = generate_mixed_vti_cmp(
    offsets=offsets,
    time_axis=time_axis,
    iso_thickness=500.0,
    iso_velocity=2000.0,
    vti_thickness=500.0,
    vti_material=material,
    frequency=frequency,
)


# ==========================================
# 4. Theoretical reference
# ==========================================

t0 = 0.9

vnmo_theoretical = np.sqrt(
    (
        0.5 * 2000.0**2
        + 0.4 * 2500.0**2
    ) / t0
)


# ==========================================
# 5. Numerical checks
# ==========================================

assert cmp.shape == (
    len(time_axis),
    len(offsets),
)

assert np.all(np.isfinite(cmp))

print("=" * 50)
print("MODEL M1")
print("=" * 50)

print(f"Number of traces: {len(offsets)}")
print(f"Number of samples: {len(time_axis)}")
print(f"CMP shape: {cmp.shape}")
print(f"Zero-offset time: {t0:.3f} s")
print(f"Theoretical Vnmo: {vnmo_theoretical:.6f} m/s")
print(f"Maximum amplitude: {np.max(cmp):.6f}")

peak_index = np.argmax(cmp[:, 0])
peak_time = time_axis[peak_index]

print(f"Zero-offset peak: {peak_time:.3f} s")

assert np.isclose(peak_time, t0, atol=dt)


# ==========================================
# 6. Visualization
# ==========================================

output_dir = Path("experiments/results/semblance")
output_dir.mkdir(parents=True, exist_ok=True)

fig, ax = plt.subplots(figsize=(8, 7))

image = ax.imshow(
    cmp,
    extent=[
        offsets[0] - 12.5,
        offsets[-1] + 12.5,
        time_axis[-1] + dt / 2,
        time_axis[0] - dt / 2,
    ],
    aspect="auto",
    cmap="gray",
    vmin=-1.0,
    vmax=1.0,
)

ax.set_xlabel("Offset (m)")
ax.set_ylabel("Time (s)")
ax.set_title("Synthetic CMP - Model M1")

fig.colorbar(
    image,
    ax=ax,
    label="Amplitude",
)

fig.tight_layout()

fig.savefig(
    output_dir / "cmp_m1.png",
    dpi=300,
    bbox_inches="tight",
)

# ==========================================
# 7. Conventional semblance analysis
# ==========================================

from pyseislab.processing.semblance import (
    windowed_semblance_panel,
    pick_semblance_maximum,
)

# Transpose CMP: (nt, nx) -> (nx, nt)
traces = cmp.T

velocities = np.arange(
    1800.0,
    2805.0,
    5.0,
)

scan_times = np.linspace(
    0.8,
    1.0,
    101,
)

half_window = 10

print("\nCalculating semblance panel...")

panel = windowed_semblance_panel(
    traces=traces,
    offsets=offsets,
    times=scan_times,
    velocities=velocities,
    dt=dt,
    half_window=half_window,
)

panel = np.asarray(panel)

assert np.all(np.isfinite(panel))
assert np.min(panel) >= -1e-10
assert np.max(panel) <= 1.0 + 1e-10


# ==========================================
# 8. Automatic picking
# ==========================================

picked_time, picked_velocity, picked_semblance = (
    pick_semblance_maximum(
        panel=panel,
        times=scan_times,
        velocities=velocities,
    )
)

velocity_error = (
    picked_velocity - vnmo_theoretical
)

relative_error = (
    100.0
    * abs(velocity_error)
    / vnmo_theoretical
)

print("\n" + "=" * 50)
print("SEMBLANCE RESULTS - MODEL M1")
print("=" * 50)

print(f"Theoretical time: {t0:.6f} s")
print(f"Picked time: {picked_time:.6f} s")

print(
    f"Theoretical Vnmo: "
    f"{vnmo_theoretical:.6f} m/s"
)

print(
    f"Picked velocity: "
    f"{picked_velocity:.6f} m/s"
)

print(
    f"Maximum semblance: "
    f"{picked_semblance:.6f}"
)

print(
    f"Velocity error: "
    f"{velocity_error:.6f} m/s"
)

print(
    f"Relative error: "
    f"{relative_error:.6f} %"
)


# ==========================================
# 9. Semblance visualization
# ==========================================

fig, ax = plt.subplots(figsize=(8, 7))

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

# Theoretical reference
ax.scatter(
    vnmo_theoretical,
    t0,
    marker="x",
    color="white",
    s=100,
    linewidths=2,
    label="Theoretical reference",
)

# Maximum semblance
ax.scatter(
    picked_velocity,
    picked_time,
    marker="o",
    facecolors="none",
    edgecolors="black",
    s=150,
    linewidths=2,
    label="Semblance maximum",
)

ax.set_xlabel("NMO velocity (m/s)")
ax.set_ylabel("Zero-offset time (s)")
ax.set_title("Conventional Semblance - Model M1")

ax.legend(loc="upper right")

fig.colorbar(
    image,
    ax=ax,
    label="Semblance",
)

fig.tight_layout()

fig.savefig(
    output_dir / "semblance_m1.png",
    dpi=300,
    bbox_inches="tight",
)

# ==========================================
# 10. Semblance with fixed zero-offset time
# ==========================================

time_index = np.argmin(
    np.abs(scan_times - t0)
)

fixed_time = scan_times[time_index]

semblance_curve = panel[time_index, :]

best_index = np.argmax(semblance_curve)

fixed_velocity = velocities[best_index]

fixed_semblance = semblance_curve[best_index]

fixed_error = (
    fixed_velocity - vnmo_theoretical
)

fixed_relative_error = (
    100.0
    * abs(fixed_error)
    / vnmo_theoretical
)

print("\n" + "=" * 50)
print("FIXED ZERO-OFFSET TIME - MODEL M1")
print("=" * 50)

print(f"Fixed time: {fixed_time:.6f} s")

print(
    f"Theoretical Vnmo: "
    f"{vnmo_theoretical:.6f} m/s"
)

print(
    f"Picked velocity: "
    f"{fixed_velocity:.6f} m/s"
)

print(
    f"Maximum semblance: "
    f"{fixed_semblance:.6f}"
)

print(
    f"Velocity error: "
    f"{fixed_error:.6f} m/s"
)

print(
    f"Relative error: "
    f"{fixed_relative_error:.6f} %"
)


# ==========================================
# 11. Semblance velocity curve
# ==========================================

fig, ax = plt.subplots(figsize=(9, 5))

ax.plot(
    velocities,
    semblance_curve,
    color="blue",
    linewidth=2,
    label="Semblance at fixed t0",
)

ax.axvline(
    vnmo_theoretical,
    color="black",
    linestyle="--",
    label="Theoretical Vnmo",
)

ax.axvline(
    fixed_velocity,
    color="red",
    linestyle="--",
    label="Estimated velocity",
)

ax.scatter(
    fixed_velocity,
    fixed_semblance,
    color="red",
    zorder=5,
)

ax.set_xlabel("NMO velocity (m/s)")
ax.set_ylabel("Semblance")

ax.set_title(
    "Velocity Scan - Model M1 - t0 = 0.9 s"
)

ax.set_ylim(0.0, 1.05)

ax.grid(alpha=0.3)
ax.legend()

fig.tight_layout()

fig.savefig(
    output_dir / "semblance_fixed_t0_m1.png",
    dpi=300,
    bbox_inches="tight",
)

# ==========================================
# 12. Influence of maximum offset
# ==========================================

from pyseislab.processing.semblance import (
    windowed_semblance_at_time_velocity,
)

maximum_offsets = [
    500.0,
    750.0,
    1000.0,
    1500.0,
    2000.0,
]

# Finer velocity sampling
fine_velocities = np.arange(
    2100.0,
    2401.0,
    1.0,
)

offset_results = []

print("\n" + "=" * 65)
print("MAXIMUM OFFSET ANALYSIS - MODEL M1")
print("=" * 65)

for maximum_offset in maximum_offsets:

    mask = offsets <= maximum_offset

    selected_offsets = offsets[mask]
    selected_traces = cmp[:, mask].T

    values = np.array([
        windowed_semblance_at_time_velocity(
            traces=selected_traces,
            offsets=selected_offsets,
            t0=t0,
            velocity=velocity,
            dt=dt,
            half_window=half_window,
        )
        for velocity in fine_velocities
    ])

    best_index = np.argmax(values)

    estimated_velocity = fine_velocities[best_index]

    maximum_semblance = values[best_index]

    absolute_error = abs(
        estimated_velocity - vnmo_theoretical
    )

    relative_error = (
        100.0
        * absolute_error
        / vnmo_theoretical
    )

    offset_results.append({
        "maximum_offset": maximum_offset,
        "number_of_traces": len(selected_offsets),
        "velocity": estimated_velocity,
        "semblance": maximum_semblance,
        "absolute_error": absolute_error,
        "relative_error": relative_error,
    })

    print(f"\nMaximum offset: {maximum_offset:.0f} m")
    print(f"Number of traces: {len(selected_offsets)}")
    print(f"Estimated velocity: {estimated_velocity:.3f} m/s")
    print(f"Maximum semblance: {maximum_semblance:.6f}")
    print(f"Absolute error: {absolute_error:.6f} m/s")
    print(f"Relative error: {relative_error:.6f} %")


# ==========================================
# 13. Offset sensitivity visualization
# ==========================================

xmax_values = [
    result["maximum_offset"]
    for result in offset_results
]

estimated_velocities = [
    result["velocity"]
    for result in offset_results
]

relative_errors = [
    result["relative_error"]
    for result in offset_results
]

fig, axes = plt.subplots(
    1, 2,
    figsize=(13, 5),
)

# Estimated velocity
axes[0].plot(
    xmax_values,
    estimated_velocities,
    "o-",
    color="blue",
    linewidth=2,
)

axes[0].axhline(
    vnmo_theoretical,
    color="black",
    linestyle="--",
    label="Theoretical Vnmo",
)

axes[0].set_xlabel("Maximum offset (m)")
axes[0].set_ylabel("Estimated velocity (m/s)")
axes[0].set_title("Velocity vs. Maximum Offset")
axes[0].grid(alpha=0.3)
axes[0].legend()

# Relative error
axes[1].plot(
    xmax_values,
    relative_errors,
    "o-",
    color="red",
    linewidth=2,
)

axes[1].set_xlabel("Maximum offset (m)")
axes[1].set_ylabel("Relative velocity error (%)")
axes[1].set_title("Velocity Error vs. Maximum Offset")
axes[1].grid(alpha=0.3)

fig.suptitle(
    "Maximum Offset Sensitivity - Model M1"
)

fig.tight_layout()

fig.savefig(
    output_dir / "offset_sensitivity_m1.png",
    dpi=300,
    bbox_inches="tight",
)

plt.show()