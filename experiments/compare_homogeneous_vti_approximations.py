
import numpy as np
import matplotlib.pyplot as plt

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.raytracing.vti_homogeneous import (
    homogeneous_vti_reflection_curve,
)

# Modelo VTI homogêneo
vp0 = 2500.0
vs0 = 1250.0
rho = 2300.0

epsilon = 0.15
delta = 0.08

depth = 1000.0

material = VTIMaterial(
    vp0=vp0,
    vs0=vs0,
    rho=rho,
    epsilon=epsilon,
    delta=delta,
)

offsets = np.arange(0.0, 2001.0, 25.0)

# Parâmetros cinemáticos
t0 = 2.0 * depth / vp0
vnmo = vp0 * np.sqrt(1.0 + 2.0 * delta)
eta = (epsilon - delta) / (1.0 + 2.0 * delta)

# 1. Traçador de raios
# A camada isotrópica tem espessura zero.
t_ray = np.array(
    homogeneous_vti_reflection_curve(
        offsets=offsets,
        depth=depth,
        material=material,
    )
)

# 2. Aproximação hiperbólica
t_hyperbolic = np.sqrt(
    t0**2 + offsets**2 / vnmo**2
)

# 3. Aproximação não hiperbólica
t_nonhyperbolic_squared = (
    t0**2
    + offsets**2 / vnmo**2
    - (
        2.0 * eta * offsets**4
        / (
            vnmo**2
            * (
                t0**2 * vnmo**2
                + (1.0 + 2.0 * eta) * offsets**2
            )
        )
    )
)

t_nonhyperbolic = np.sqrt(
    t_nonhyperbolic_squared
)

# Diferenças em milissegundos
error_hyperbolic = (
    t_hyperbolic - t_ray
) * 1000.0

error_nonhyperbolic = (
    t_nonhyperbolic - t_ray
) * 1000.0

# Gráficos
fig, axes = plt.subplots(
    1, 2, figsize=(13, 5)
)

axes[0].plot(
    offsets, t_ray,
    label="PySeisLab - Ray tracing",
    linewidth=2,
)

axes[0].plot(
    offsets, t_hyperbolic,
    "--", label="NMO hiperbólico",
)

axes[0].plot(
    offsets, t_nonhyperbolic,
    ":", label="Alkhalifah-Tsvankin",
    linewidth=2,
)

axes[0].set_xlabel("Offset (m)")
axes[0].set_ylabel("Tempo de reflexão (s)")
axes[0].set_title("Tempos de reflexão - VTI homogêneo")
axes[0].invert_yaxis()
axes[0].legend()
axes[0].grid(True, alpha=0.3)

axes[1].plot(
    offsets, error_hyperbolic,
    label="NMO hiperbólico",
)

axes[1].plot(
    offsets, error_nonhyperbolic,
    label="Alkhalifah-Tsvankin",
)

axes[1].axhline(0, color="black", linewidth=0.8)
axes[1].set_xlabel("Offset (m)")
axes[1].set_ylabel("Diferença em relação ao raio (ms)")
axes[1].set_title("Erros das aproximações")
axes[1].legend()
axes[1].grid(True, alpha=0.3)

plt.tight_layout()
plt.show()

print(f"Vnmo = {vnmo:.4f} m/s")
print(f"Eta = {eta:.6f}")
print(
    "Erro máximo NMO hiperbólico:",
    f"{np.max(np.abs(error_hyperbolic)):.6f} ms",
)
print(
    "Erro máximo Alkhalifah-Tsvankin:",
    f"{np.max(np.abs(error_nonhyperbolic)):.6f} ms",
)
