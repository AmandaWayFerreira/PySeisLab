
import numpy as np
import matplotlib.pyplot as plt

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.raytracing.vti_layered import (
    mixed_reflection_traveltime_curve,
)

# Camada 1: isotrópica
h1 = 500.0
v1 = 2000.0

# Camada 2: VTI
h2 = 500.0
vp0 = 2500.0
vs0 = 1250.0
rho = 2300.0
epsilon = 0.15
delta = 0.08

material = VTIMaterial(
    vp0=vp0,
    vs0=vs0,
    rho=rho,
    epsilon=epsilon,
    delta=delta,
)

offsets = np.arange(0.0, 2001.0, 25.0)

# Tempos verticais de cada camada
t01 = 2.0 * h1 / v1
t02 = 2.0 * h2 / vp0
t0 = t01 + t02

# Velocidades NMO por camada
vnmo1 = v1
vnmo2 = vp0 * np.sqrt(1.0 + 2.0 * delta)

# Velocidade NMO efetiva
vnmo_eff = np.sqrt(
    (
        t01 * vnmo1**2
        + t02 * vnmo2**2
    ) / t0
)

# Traçador de raios estratificado
t_ray = np.array(
    mixed_reflection_traveltime_curve(
        offsets=offsets,
        iso_thickness=h1,
        iso_velocity=v1,
        vti_thickness=h2,
        vti_material=material,
    )
)

# Aproximação hiperbólica efetiva
t_hyperbolic = np.sqrt(
    t0**2 + offsets**2 / vnmo_eff**2
)

error_ms = (t_hyperbolic - t_ray) * 1000.0

fig, axes = plt.subplots(1, 2, figsize=(13, 5))

axes[0].plot(
    offsets, t_ray,
    label="PySeisLab - Ray tracing",
    linewidth=2,
)
axes[0].plot(
    offsets, t_hyperbolic,
    "--",
    label="NMO hiperbólico efetivo",
    linewidth=2,
)
axes[0].set_xlabel("Offset (m)")
axes[0].set_ylabel("Tempo de reflexão (s)")
axes[0].set_title("Reflexão na segunda interface")
axes[0].invert_yaxis()
axes[0].legend()
axes[0].grid(True, alpha=0.3)

axes[1].plot(offsets, error_ms, linewidth=2)
axes[1].axhline(0, color="black", linewidth=0.8)
axes[1].set_xlabel("Offset (m)")
axes[1].set_ylabel("Diferença (ms)")
axes[1].set_title("NMO efetivo menos ray tracing")
axes[1].grid(True, alpha=0.3)

plt.tight_layout()
plt.show()

print(f"Tempo vertical t0 = {t0:.6f} s")
print(f"Vnmo efetiva = {vnmo_eff:.4f} m/s")
print(
    "Erro máximo absoluto:",
    f"{np.max(np.abs(error_ms)):.6f} ms",
)
print(
    "Diferença no offset máximo:",
    f"{error_ms[-1]:.6f} ms",
)



# Modelo de referência: duas camadas isotrópicas
material_iso = VTIMaterial(
    vp0=vp0,
    vs0=vs0,
    rho=rho,
    epsilon=0.0,
    delta=0.0,
)

t_ray_iso = np.array(
    mixed_reflection_traveltime_curve(
        offsets=offsets,
        iso_thickness=h1,
        iso_velocity=v1,
        vti_thickness=h2,
        vti_material=material_iso,
    )
)

# Vnmo efetiva do modelo isotrópico estratificado
vnmo_eff_iso = np.sqrt(
    (t01 * v1**2 + t02 * vp0**2) / t0
)

t_hyperbolic_iso = np.sqrt(
    t0**2 + offsets**2 / vnmo_eff_iso**2
)

error_iso_ms = (
    t_hyperbolic_iso - t_ray_iso
) * 1000.0

# Comparação dos desvios hiperbólicos
plt.figure(figsize=(9, 5))

plt.plot(
    offsets,
    error_iso_ms,
    label="Estratificado isotrópico",
    linewidth=2,
)

plt.plot(
    offsets,
    error_ms,
    label="Estratificado com VTI",
    linewidth=2,
)

plt.axhline(0, color="black", linewidth=0.8)
plt.xlabel("Offset (m)")
plt.ylabel("NMO menos ray tracing (ms)")
plt.title("Influência da estratificação e da anisotropia")
plt.legend()
plt.grid(True, alpha=0.3)
plt.tight_layout()
plt.show()

print(
    "Erro máximo isotrópico:",
    f"{np.max(np.abs(error_iso_ms)):.6f} ms",
)
print(
    "Erro máximo VTI:",
    f"{np.max(np.abs(error_ms)):.6f} ms",
)
