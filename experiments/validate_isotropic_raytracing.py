
import numpy as np
import matplotlib.pyplot as plt

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.raytracing.vti_layered import (
    mixed_reflection_traveltime_curve,
)

# Modelo isotrópico homogêneo
velocity = 2500.0
depth = 1000.0

material = VTIMaterial(
    vp0=velocity,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.0,
    delta=0.0,
)

offsets = np.arange(0.0, 2001.0, 25.0)

# Solução analítica independente
t_analytical = (
    np.sqrt(4.0 * depth**2 + offsets**2)
    / velocity
)

# Solução numérica do PySeisLab
t_ray = np.array(
    mixed_reflection_traveltime_curve(
        offsets=offsets,
        iso_thickness=500.0,
        iso_velocity=velocity,
        vti_thickness=500.0,
        vti_material=material,
    )
)

# Erro absoluto em milissegundos
error_ms = np.abs(t_ray - t_analytical) * 1000.0

fig, axes = plt.subplots(1, 2, figsize=(13, 5))

# Tempos de reflexão
axes[0].plot(
    offsets,
    t_analytical,
    label="Solução analítica",
    linewidth=2,
)

axes[0].plot(
    offsets,
    t_ray,
    "--",
    label="PySeisLab - Ray tracing",
    linewidth=2,
)

axes[0].set_xlabel("Offset (m)")
axes[0].set_ylabel("Tempo de reflexão (s)")
axes[0].set_title("Validação analítica isotrópica")
axes[0].invert_yaxis()
axes[0].legend()
axes[0].grid(True, alpha=0.3)

# Erro temporal
axes[1].plot(offsets, error_ms, linewidth=2)
axes[1].set_xlabel("Offset (m)")
axes[1].set_ylabel("Erro absoluto (ms)")
axes[1].set_title("Erro do traçador de raios")
axes[1].grid(True, alpha=0.3)

plt.tight_layout()
plt.show()

print(f"Erro máximo: {np.max(error_ms):.8f} ms")
print(f"Erro médio: {np.mean(error_ms):.8f} ms")
