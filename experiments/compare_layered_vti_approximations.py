
import numpy as np
import matplotlib.pyplot as plt

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.raytracing.vti_layered import (
    mixed_reflection_traveltime_curve,
)

# -------------------------------------
# 1. Modelo geológico
# -------------------------------------

h1 = 500.0
v1 = 2000.0

h2 = 500.0

material = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.15,
    delta=0.08,
)

offsets = np.arange(0.0, 2000.0 + 25.0, 25.0)

# -------------------------------------
# 2. Tempos pelo traçador de raios
# -------------------------------------

t_ray = np.asarray(
    mixed_reflection_traveltime_curve(
        offsets,
        h1,
        v1,
        h2,
        material,
    )
)

# -------------------------------------
# 3. Parâmetros efetivos
# -------------------------------------

t01 = 2.0 * h1 / v1
t02 = 2.0 * h2 / material.vp0
t0 = t01 + t02

vnmo1 = v1
vnmo2 = material.vp0 * np.sqrt(
    1.0 + 2.0 * material.delta
)

vnmo_eff = np.sqrt(
    (t01 * vnmo1**2 + t02 * vnmo2**2) / t0
)

eta1 = 0.0

eta2 = (
    (material.epsilon - material.delta)
    / (1.0 + 2.0 * material.delta)
)

eta_eff = (
    (
        t01 * vnmo1**4 * (1.0 + 8.0 * eta1)
        + t02 * vnmo2**4 * (1.0 + 8.0 * eta2)
    )
    / (t0 * vnmo_eff**4)
    - 1.0
) / 8.0

# -------------------------------------
# 4. Aproximação hiperbólica
# -------------------------------------

t_hyperbolic = np.sqrt(
    t0**2 + offsets**2 / vnmo_eff**2
)

# -------------------------------------
# 5. Expansão de quarta ordem
# -------------------------------------

A2 = 1.0 / vnmo_eff**2

# Coeficiente validado anteriormente
A4 = -5.0598017174e-15

t_fourth = np.sqrt(
    t0**2
    + A2 * offsets**2
    + A4 * offsets**4
)

# -------------------------------------
# 6. Aproximação Alkhalifah-Tsvankin
# -------------------------------------

t_at_squared = (
    t0**2
    + offsets**2 / vnmo_eff**2
    - (
        2.0 * eta_eff * offsets**4
        / (
            vnmo_eff**2
            * (
                t0**2 * vnmo_eff**2
                + (1.0 + 2.0 * eta_eff) * offsets**2
            )
        )
    )
)

t_at = np.sqrt(t_at_squared)

# -------------------------------------
# 7. Erros em milissegundos
# -------------------------------------

error_hyperbolic = 1000.0 * (
    t_hyperbolic - t_ray
)

error_fourth = 1000.0 * (
    t_fourth - t_ray
)

error_at = 1000.0 * (
    t_at - t_ray
)

# -------------------------------------
# 8. Gráfico dos tempos
# -------------------------------------

plt.figure(figsize=(10, 6))

plt.plot(
    offsets, t_ray,
    color="black",
    linewidth=2.5,
    label="Traçador de raios qP",
)

plt.plot(
    offsets, t_hyperbolic,
    "--",
    linewidth=1.8,
    label="NMO hiperbólica",
)

plt.plot(
    offsets, t_fourth,
    "-.",
    linewidth=1.8,
    label="Expansão de 4ª ordem",
)

plt.plot(
    offsets, t_at,
    ":",
    linewidth=2.5,
    label="Alkhalifah-Tsvankin",
)

plt.xlabel("Offset (m)")
plt.ylabel("Tempo de reflexão (s)")
plt.title(
    "PySeisLab - Comparação de tempos "
    "no modelo isotrópico-VTI"
)
plt.grid(alpha=0.3)
plt.legend()
plt.tight_layout()

plt.savefig(
    "experiments/layered_vti_traveltimes.png",
    dpi=300,
)

# -------------------------------------
# 9. Gráfico dos erros
# -------------------------------------

plt.figure(figsize=(10, 6))

plt.axhline(
    0.0,
    color="black",
    linewidth=1.0,
)

plt.plot(
    offsets,
    error_hyperbolic,
    label="NMO hiperbólica",
)

plt.plot(
    offsets,
    error_fourth,
    label="Expansão de 4ª ordem",
)

plt.plot(
    offsets,
    error_at,
    label="Alkhalifah-Tsvankin",
)

plt.xlabel("Offset (m)")
plt.ylabel("Erro de tempo (ms)")
plt.title(
    "PySeisLab - Erros das aproximações "
    "em relação ao traçador"
)
plt.grid(alpha=0.3)
plt.legend()
plt.tight_layout()

plt.savefig(
    "experiments/layered_vti_errors.png",
    dpi=300,
)

# -------------------------------------
# 10. Resumo numérico
# -------------------------------------

print("\nMODELO ISOTRÓPICO-VTI")
print(f"t0 = {t0:.6f} s")
print(f"Vnmo efetiva = {vnmo_eff:.4f} m/s")
print(f"eta efetivo = {eta_eff:.8f}")
print(f"A4 = {A4:.10e}")

print("\nERROS MÁXIMOS ABSOLUTOS")

for name, error in [
    ("NMO hiperbólica", error_hyperbolic),
    ("Quarta ordem", error_fourth),
    ("Alkhalifah-Tsvankin", error_at),
]:
    index = np.argmax(np.abs(error))

    print(
        f"{name}: {abs(error[index]):.6f} ms "
        f"(offset = {offsets[index]:.0f} m, "
        f"erro assinado = {error[index]:+.6f} ms)"
    )

plt.show()
