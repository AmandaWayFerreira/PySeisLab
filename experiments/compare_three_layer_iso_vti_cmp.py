import numpy as np
import matplotlib.pyplot as plt

from pyseislab.elastic.vti_material import VTIMaterial

from pyseislab.synthetic.vti_cmp import (
    generate_three_layer_vti_cmp,
)

from pyseislab.raytracing.vti_layered import (
    three_layer_reflection_traveltimes,
)


# ==========================================
# 1. MODELOS GEOLOGICOS
# ==========================================

# Modelo A: camada intermediaria isotropica
# epsilon = delta = 0 representa o limite isotropico

material_iso = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.0,
    delta=0.0,
)

# Modelo B: camada intermediaria VTI

material_vti = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.15,
    delta=0.08,
)


# ==========================================
# 2. GEOMETRIA DE AQUISICAO
# ==========================================

offsets = np.arange(0.0, 1001.0, 25.0)

dt = 0.001

time_axis = np.arange(0.0, 1.5, dt)


# ==========================================
# 3. GERAR OS DOIS CMPs
# ==========================================

common_parameters = dict(
    offsets=offsets,
    time_axis=time_axis,
    iso_thickness=500.0,
    iso_velocity=2000.0,
    vti_thickness=500.0,
    frequency=25.0,
    amplitude_first=1.0,
    amplitude_second=0.7,
)

cmp_iso = generate_three_layer_vti_cmp(
    **common_parameters,
    vti_material=material_iso,
)

cmp_vti = generate_three_layer_vti_cmp(
    **common_parameters,
    vti_material=material_vti,
)


# ==========================================
# 4. CALCULAR TEMPOS DE REFLEXAO
# ==========================================

first_iso, second_iso = (
    three_layer_reflection_traveltimes(
        offsets=offsets,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material_iso,
    )
)

first_vti, second_vti = (
    three_layer_reflection_traveltimes(
        offsets=offsets,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material_vti,
    )
)


# ==========================================
# 5. VISUALIZACAO LADO A LADO
# ==========================================

fig, axes = plt.subplots(
    1, 2,
    figsize=(14, 7),
    sharex=True,
    sharey=True,
)

models = [
    (
        cmp_iso,
        first_iso,
        second_iso,
        "Modelo A - 3 camadas isotropicas",
    ),
    (
        cmp_vti,
        first_vti,
        second_vti,
        "Modelo B - Camada intermediaria VTI",
    ),
]

for ax, (cmp, first, second, title) in zip(
    axes, models
):

    ax.imshow(
        cmp,
        aspect="auto",
        cmap="gray",
        extent=[
            offsets[0],
            offsets[-1],
            time_axis[-1],
            time_axis[0],
        ],
        vmin=-0.5,
        vmax=0.5,
        interpolation="nearest",
    )

    ax.plot(
        offsets,
        first,
        "r--",
        linewidth=1.0,
        label="Reflexao 1",
    )

    ax.plot(
        offsets,
        second,
        "b--",
        linewidth=1.0,
        label="Reflexao 2",
    )

    ax.set_title(title)
    ax.set_xlabel("Offset (m)")
    ax.legend()

# Escala de tempo nos dois sismogramas

for ax in axes:
    ax.set_ylabel("Tempo (s)")

    ax.tick_params(
        axis="y",
        labelleft=True
    )

    ax.set_yticks(
        np.arange(0.3, 1.21, 0.1)
    )

    ax.set_ylim(1.2, 0.3)

plt.suptitle(
    "PySeisLab - Comparacao CMP Isotropico x VTI",
    fontsize=14,
)

plt.tight_layout()
plt.show()


# ==========================================
# 6. DIFERENCA DOS TEMPOS
# ==========================================

print("\nComparacao da segunda reflexao")
print("Offset | Isotropico | VTI | Diferenca (ms)")

for x, ti, tv in zip(
    offsets,
    second_iso,
    second_vti,
):

    difference_ms = (ti - tv) * 1000.0

    print(
        f"{x:6.0f} | "
        f"{ti:.6f} | "
        f"{tv:.6f} | "
        f"{difference_ms:+.3f}"
    )


# Comparacao quantitativa dos tempos

difference_ms = (
    np.array(second_iso) - np.array(second_vti)
) * 1000.0

fig, ax = plt.subplots(figsize=(9, 5))

ax.plot(
    offsets,
    difference_ms,
    color="darkblue",
    linewidth=2,
    marker="o",
    markersize=3,
)

ax.axhline(0, color="black", linestyle="--")

ax.set_xlabel("Offset (m)")
ax.set_ylabel("Diferença de tempo (ms)")
ax.set_title(
    "PySeisLab - Efeito da anisotropia VTI no tempo de reflexão"
)

ax.grid(True, alpha=0.3)

plt.tight_layout()
plt.show()