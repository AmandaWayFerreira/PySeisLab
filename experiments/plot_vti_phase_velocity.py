import math
import numpy as np
import matplotlib.pyplot as plt

from pyseislab.elastic.vti_material import (
    VTIMaterial,
)

from pyseislab.elastic.christoffel import (
    phase_velocities_xz,
)


# ==================================================
# MATERIAIS
# ==================================================

isotropic = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.0,
    delta=0.0,
)

vti = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.15,
    delta=0.08,
)


# ==================================================
# ÂNGULOS DE FASE
# ==================================================

angles_deg = np.linspace(
    0.0,
    90.0,
    181,
)

angles_rad = np.radians(
    angles_deg
)


# ==================================================
# VELOCIDADES qP
# ==================================================

vp_isotropic = []
vp_vti = []

for theta in angles_rad:

    v_qp_iso, _ = phase_velocities_xz(
        material=isotropic,
        theta=theta,
    )

    v_qp_vti, _ = phase_velocities_xz(
        material=vti,
        theta=theta,
    )

    vp_isotropic.append(
        v_qp_iso
    )

    vp_vti.append(
        v_qp_vti
    )


# ==================================================
# RESULTADOS NUMÉRICOS
# ==================================================

print()
print("VELOCIDADE DE FASE qP")
print("--------------------------------")

for angle in [
    0.0,
    30.0,
    45.0,
    60.0,
    90.0,
]:

    theta = math.radians(
        angle
    )

    vp_iso, _ = phase_velocities_xz(
        material=isotropic,
        theta=theta,
    )

    vp_aniso, _ = phase_velocities_xz(
        material=vti,
        theta=theta,
    )

    print(
        f"{angle:5.1f}° | "
        f"Isotrópico = {vp_iso:8.2f} m/s | "
        f"VTI = {vp_aniso:8.2f} m/s"
    )


# ==================================================
# GRÁFICO
# ==================================================

plt.figure(
    figsize=(10, 7)
)

plt.plot(
    angles_deg,
    vp_isotropic,
    linewidth=2,
    label="Isotrópico",
)

plt.plot(
    angles_deg,
    vp_vti,
    linewidth=2,
    label="VTI",
)

plt.xlabel(
    "Ângulo de fase a partir da vertical (°)"
)

plt.ylabel(
    "Velocidade de fase qP (m/s)"
)

plt.title(
    "PySeisLab - Velocidade de fase qP"
)

plt.grid(
    alpha=0.25
)

plt.legend()

plt.tight_layout()

plt.show()
