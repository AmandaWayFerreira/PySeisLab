import numpy as np
import matplotlib.pyplot as plt

from pyseislab.raytracing.layered import (
    layered_reflection_travel_time,
    nmo_reflection_time,
    rms_velocity,
)


# ==================================================
# MODELO ATÉ O SEGUNDO REFLETOR
# ==================================================

# Primeiro refletor: 500 m
# Segundo refletor: 1000 m
#
# Portanto, para o segundo refletor o raio atravessa:
# camada 1 -> 500 m, Vp = 2000 m/s
# camada 2 -> 500 m, Vp = 2500 m/s

thicknesses = [
    500.0,
    500.0,
]

velocities = [
    2000.0,
    2500.0,
]


# ==================================================
# OFFSETS
# ==================================================

offsets = np.arange(
    0.0,
    2001.0,
    50.0,
)


# ==================================================
# TEMPOS PELO RAY TRACING
# ==================================================

ray_times = np.array([
    layered_reflection_travel_time(
        thicknesses=thicknesses,
        velocities=velocities,
        offset=offset,
    )
    for offset in offsets
])


# ==================================================
# HIPÉRBOLE NMO COM VELOCIDADE RMS
# ==================================================

nmo_times = np.array([
    nmo_reflection_time(
        thicknesses=thicknesses,
        velocities=velocities,
        offset=offset,
    )
    for offset in offsets
])


# ==================================================
# HIPÉRBOLE DO PICK DO SEMBLANCE
# ==================================================

picked_t0 = 0.880
picked_velocity = 2270.0

picked_times = np.sqrt(
    picked_t0 ** 2
    + offsets ** 2 / picked_velocity ** 2
)


# ==================================================
# PARÂMETROS TEÓRICOS
# ==================================================

vrms = rms_velocity(
    thicknesses=thicknesses,
    velocities=velocities,
)

t0 = 2.0 * sum(
    thickness / velocity
    for thickness, velocity in zip(
        thicknesses,
        velocities,
    )
)

print()
print("COMPARAÇÃO RAY TRACING x NMO")
print("--------------------------------")

print(
    f"t0 teórico = {t0:.6f} s"
)

print(
    f"Vrms = {vrms:.2f} m/s"
)

print()
print(
    "Offset | Ray tracing | NMO RMS | Diferença"
)

for offset, ray_t, nmo_t in zip(
    offsets,
    ray_times,
    nmo_times,
):
    print(
        f"{offset:6.0f} | "
        f"{ray_t:11.6f} | "
        f"{nmo_t:7.6f} | "
        f"{(ray_t - nmo_t) * 1000:8.3f} ms"
    )


# ==================================================
# FIGURA 1 - CURVAS DE TEMPO
# ==================================================

plt.figure(
    figsize=(10, 7)
)

plt.plot(
    offsets,
    ray_times,
    "o",
    markersize=4,
    label="Ray tracing",
)

plt.plot(
    offsets,
    nmo_times,
    linewidth=2,
    label="NMO - Vrms",
)

plt.plot(
    offsets,
    picked_times,
    "--",
    linewidth=2,
    label="Hipérbole do pick de semblance",
)

plt.xlabel(
    "Offset (m)"
)

plt.ylabel(
    "Tempo (s)"
)

plt.title(
    "Segundo refletor - Ray tracing vs. aproximação hiperbólica"
)

plt.gca().invert_yaxis()

plt.grid(
    alpha=0.25
)

plt.legend()

plt.tight_layout()

plt.show()


# ==================================================
# FIGURA 2 - RESÍDUO RAY TRACING - NMO
# ==================================================

residual_ms = (
    ray_times - nmo_times
) * 1000.0

plt.figure(
    figsize=(10, 6)
)

plt.plot(
    offsets,
    residual_ms,
    "o-",
)

plt.axhline(
    0.0,
    linewidth=1,
)

plt.xlabel(
    "Offset (m)"
)

plt.ylabel(
    "t_ray - t_NMO (ms)"
)

plt.title(
    "Erro da aproximação hiperbólica em relação ao ray tracing"
)

plt.grid(
    alpha=0.25
)

plt.tight_layout()

plt.show()