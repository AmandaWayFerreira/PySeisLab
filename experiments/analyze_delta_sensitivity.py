import numpy as np
import matplotlib.pyplot as plt

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.raytracing.vti_layered import (
    mixed_reflection_traveltime_curve,
)

offsets = np.arange(0.0, 1001.0, 25.0)

delta_values = [0.0, 0.04, 0.08, 0.12]

fig, ax = plt.subplots(figsize=(10, 6))

for delta in delta_values:

    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2300.0,
        epsilon=0.15,
        delta=delta,
    )

    times = mixed_reflection_traveltime_curve(
        offsets=offsets,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
    )

    ax.plot(
        offsets,
        times,
        label=f"delta = {delta:.2f}",
    )

ax.set_xlabel("Offset (m)")
ax.set_ylabel("Tempo de reflexão (s)")
ax.set_title("PySeisLab - Sensibilidade ao parâmetro delta")
ax.invert_yaxis()
ax.grid(True, alpha=0.3)
ax.legend()

plt.tight_layout()
plt.show()