import numpy as np
import matplotlib.pyplot as plt

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.raytracing.vti_layered import (
    mixed_reflection_traveltime,
)

# Modelo isotropico de referencia
material_iso = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.0,
    delta=0.0,
)

# Modelo anisotropico VTI
material_vti = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.15,
    delta=0.08,
)

# Geometria das camadas
h_iso = 500.0
v_iso = 2000.0
h_vti = 500.0

# Offsets de 0 a 1000 metros
offsets = np.linspace(0.0, 1000.0, 21)

times_iso = []
times_vti = []

for offset in offsets:

    t_iso = mixed_reflection_traveltime(
        offset=offset,
        iso_thickness=h_iso,
        iso_velocity=v_iso,
        vti_thickness=h_vti,
        vti_material=material_iso,
    )

    print(f"Calculando offset VTI: {offset:.1f} m")

    t_vti = mixed_reflection_traveltime(
        offset=offset,
        iso_thickness=h_iso,
        iso_velocity=v_iso,
        vti_thickness=h_vti,
        vti_material=material_vti,
    )

    times_iso.append(t_iso)
    times_vti.append(t_vti)

times_iso = np.array(times_iso)
times_vti = np.array(times_vti)

# Diferenca entre os tempos
difference_ms = (times_iso - times_vti) * 1000.0

print("Offset (m) | Isotropico (s) | VTI (s) | Diferenca (ms)")

for offset, t_iso, t_vti, dt in zip(
    offsets, times_iso, times_vti, difference_ms
):
    print(
        f"{offset:8.1f} | "
        f"{t_iso:13.6f} | "
        f"{t_vti:7.6f} | "
        f"{dt:12.3f}"
    )

# Grafico
plt.figure(figsize=(9, 6))

plt.plot(
    offsets,
    times_iso,
    "b-o",
    label="Isotropico",
)

plt.plot(
    offsets,
    times_vti,
    "r--s",
    label="VTI",
)

plt.xlabel("Offset (m)")
plt.ylabel("Tempo de reflexao (s)")
plt.title("Comparacao de tempos de reflexao: Isotropico x VTI")
plt.legend()
plt.grid(True)

# Convencao sismica: tempo aumentando para baixo
plt.gca().invert_yaxis()

plt.tight_layout()
plt.show()