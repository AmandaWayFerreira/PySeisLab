import numpy as np
import matplotlib.pyplot as plt

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.synthetic.vti_cmp import generate_mixed_vti_cmp
from pyseislab.raytracing.vti_layered import (
    mixed_reflection_traveltime_curve,
)


# 1. Modelo VTI
material = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.15,
    delta=0.08,
)

# 2. Geometria de aquisição
offsets = np.arange(0.0, 1001.0, 25.0)

# 3. Eixo temporal
dt = 0.001
time_axis = np.arange(0.0, 1.5, dt)

# 4. Gerar CMP com o solver VTI
cmp = generate_mixed_vti_cmp(
    offsets=offsets,
    time_axis=time_axis,
    iso_thickness=500.0,
    iso_velocity=2000.0,
    vti_thickness=500.0,
    vti_material=material,
    frequency=25.0,
)

# 5. Tempos de reflexão
traveltimes = mixed_reflection_traveltime_curve(
    offsets=offsets,
    iso_thickness=500.0,
    iso_velocity=2000.0,
    vti_thickness=500.0,
    vti_material=material,
)

# 6. Visualizacao com dois paineis

fig, axes = plt.subplots(
    1, 2,
    figsize=(14, 6),
    sharey=True,
)

# Painel 1: imagem em escala de cinza

axes[0].imshow(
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

axes[0].plot(
    offsets,
    traveltimes,
    "r--",
    linewidth=1.2,
    label="Solver VTI",
)

axes[0].set_title("CMP - escala de cinza")
axes[0].set_xlabel("Offset (m)")
axes[0].set_ylabel("Tempo (s)")
axes[0].legend()


# Painel 2: representacao wiggle

trace_spacing = offsets[1] - offsets[0]
scale = 0.35 * trace_spacing

for j, offset in enumerate(offsets):

    trace = cmp[:, j]

    wiggle = offset + scale * trace

    axes[1].plot(
        wiggle,
        time_axis,
        color="black",
        linewidth=0.7,
    )

    axes[1].fill_betweenx(
        time_axis,
        offset,
        wiggle,
        where=(trace > 0),
        color="black",
    )

axes[1].set_title("CMP - traços wiggle")
axes[1].set_xlabel("Offset (m)")

axes[1].set_xlim(
    offsets[0] - trace_spacing,
    offsets[-1] + trace_spacing,
)

axes[1].set_ylim(1.15, 0.75)

axes[0].set_ylim(1.15, 0.75)

plt.tight_layout()
plt.show()