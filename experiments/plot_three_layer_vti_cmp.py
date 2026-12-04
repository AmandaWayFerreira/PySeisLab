import numpy as np
import matplotlib.pyplot as plt

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.synthetic.vti_cmp import (
    generate_three_layer_vti_cmp,
)
from pyseislab.raytracing.vti_layered import (
    three_layer_reflection_traveltimes,
)


# 1. Modelo geologico
material = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.15,
    delta=0.08,
)

# 2. Geometria de aquisicao
offsets = np.arange(0.0, 1001.0, 25.0)

# 3. Eixo temporal
dt = 0.001
time_axis = np.arange(0.0, 1.5, dt)

# 4. Gerar CMP com duas reflexoes
cmp = generate_three_layer_vti_cmp(
    offsets=offsets,
    time_axis=time_axis,
    iso_thickness=500.0,
    iso_velocity=2000.0,
    vti_thickness=500.0,
    vti_material=material,
    frequency=25.0,
    amplitude_first=1.0,
    amplitude_second=0.7,
)

# 5. Calcular tempos de reflexao
first_times, second_times = (
    three_layer_reflection_traveltimes(
        offsets=offsets,
        iso_thickness=500.0,
        iso_velocity=2000.0,
        vti_thickness=500.0,
        vti_material=material,
    )
)

# 6. Visualizacao
fig, axes = plt.subplots(
    1, 2,
    figsize=(14, 7),
    sharey=True,
)

# Painel 1: escala de cinza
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
    first_times,
    "r--",
    linewidth=1.2,
    label="Reflexao 1 - isotropica",
)

axes[0].plot(
    offsets,
    second_times,
    "b--",
    linewidth=1.2,
    label="Reflexao 2 - VTI",
)

axes[0].set_title("CMP - escala de cinza")
axes[0].set_xlabel("Offset (m)")
axes[0].set_ylabel("Tempo (s)")
axes[0].legend()


# Painel 2: tracos wiggle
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

axes[1].set_title("CMP - tracos wiggle")
axes[1].set_xlabel("Offset (m)")

axes[1].set_xlim(
    offsets[0] - trace_spacing,
    offsets[-1] + trace_spacing,
)

# Mostrar as duas reflexoes
axes[0].set_ylim(1.2, 0.3)

plt.tight_layout()
plt.show()