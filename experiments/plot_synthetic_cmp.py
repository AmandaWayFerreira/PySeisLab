import matplotlib.pyplot as plt

from pyseislab.elastic.material import Material
from pyseislab.geology.geometry import HorizontalGeometry
from pyseislab.geology.interface import Interface
from pyseislab.geology.layer import Layer
from pyseislab.geology.earth_model import EarthModel

from pyseislab.acquisition.cmp_acquisition import (
    CMPAcquisition,
)

from pyseislab.synthetic.cmp import (
    synthetic_cmp_from_earth_model,
)


# --------------------------------------------------
# Modelo geológico
# --------------------------------------------------

surface = Interface(
    "Surface",
    0,
    3000,  # ( 0 - 300 )define o domínio horizontal do modelo geológico
    HorizontalGeometry(0) #profundidade da interface
)

interface1 = Interface(
    "Interface 1",
    0,
    3000,
    HorizontalGeometry(500) #profundidade da interface
)

interface2 = Interface(
    "Interface 2",
    0,
    3000,
    HorizontalGeometry(1000) #profundidade da interface
)

bottom = Interface(
    "Bottom",
    0,
    3000,
    HorizontalGeometry(1500) #profundidade da interface
)

material1 = Material(
    2000,     #velocidade de propagação da onda P (m/s)
    1000,     #velocidade de propagação da onda S (m/s)
    2200      #densidade (kg/m^3)
)

material2 = Material(
    2500,     #velocidade de propagação da onda P (m/s)
    1250,       #velocidade de propagação da onda S (m/s)
    2300    #densidade (kg/m^3)
)

material3 = Material(
    3000,     #velocidade de propagação da onda P (m/s)
    1500,     #velocidade de propagação da onda S (m/s)
    2400      #densidade (kg/m^3)
)

model = EarthModel([
    Layer(
        "Layer 1",
        surface,   #topo da camada
        interface1, #base da camada
        material1   #propriedades do material da camada
    ),
    Layer(
        "Layer 2",
        interface1,   #topo da camada
        interface2,  #base da camada
        material2    #propriedades do material da camada
    ),
    Layer(
        "Layer 3",
        interface2,  #topo da camada
        bottom,    #base da camada
        material3   #propriedades do material da camada
    ),
])


# --------------------------------------------------
# Aquisição CMP
# --------------------------------------------------

offsets = list(
    range(
        0,
        2001,
        50
    )
)

acquisition = CMPAcquisition(
    midpoint=1500,
    offsets=offsets
)

gather = acquisition.create_gather()


# --------------------------------------------------
# Geração do CMP
# --------------------------------------------------

times, offsets, traces = (
    synthetic_cmp_from_earth_model(
        earth_model=model,
        cmp_gather=gather,
        frequency=25.0,
        dt=0.002,
        duration=2.0
    )
)


# --------------------------------------------------
# Visualização do CMP
# Amplitude image + wiggle traces
# --------------------------------------------------

import numpy as np

# traces originalmente:
# [n_traces][n_samples]
#
# Para a imagem queremos:
# [n_samples][n_traces]
data = np.array(traces).T

times_array = np.array(times)
offsets_array = np.array(offsets)

# --------------------------------------------------
# Figura com dois painéis
# --------------------------------------------------

fig, (ax_image, ax_wiggle) = plt.subplots(
    1,
    2,
    figsize=(15, 8),
    sharey=True
)

fig.suptitle(
    "Synthetic CMP - Isotropic Layered Model",
    fontsize=16
)


# ==================================================
# PAINEL 1 - IMAGEM DE AMPLITUDE
# ==================================================

max_amplitude = np.max(
    np.abs(data)
)

image = ax_image.imshow(
    data,
    aspect="auto",
    cmap="seismic",
    vmin=-max_amplitude,
    vmax=max_amplitude,
    extent=[
        offsets_array[0],
        offsets_array[-1],
        times_array[-1],
        times_array[0],
    ],
    interpolation="bilinear",
)

ax_image.set_title(
    "Amplitude Image"
)

ax_image.set_xlabel(
    "Offset (m)"
)

ax_image.set_ylabel(
    "Time (s)"
)

ax_image.xaxis.set_label_position("top")
ax_image.xaxis.tick_top()

colorbar = fig.colorbar(
    image,
    ax=ax_image,
    pad=0.02
)

colorbar.set_label(
    "Amplitude"
)


# ==================================================
# PAINEL 2 - WIGGLE TRACES
# ==================================================

ax_wiggle.set_title(
    "Wiggle Traces"
)

ax_wiggle.set_xlabel(
    "Offset (m)"
)

ax_wiggle.set_ylabel(
    "Time (s)"
)

ax_wiggle.xaxis.set_label_position("top")
ax_wiggle.xaxis.tick_top()

# Força a exibição dos valores do eixo Y
# mesmo usando sharey=True
ax_wiggle.tick_params(
    axis="y",
    labelleft=True
)

# Distância média entre os traços
if len(offsets_array) > 1:
    trace_spacing = np.mean(
        np.diff(offsets_array)
    )
else:
    trace_spacing = 1.0

# Controla a largura dos wiggles
wiggle_scale = 0.8 * trace_spacing

for trace_index, offset in enumerate(
    offsets_array
):
    trace = data[:, trace_index]

    # Normalização global do gather
    if max_amplitude > 0:
        scaled_trace = (
            trace
            / max_amplitude
            * wiggle_scale
        )
    else:
        scaled_trace = trace

    wiggle_x = (
        offset + scaled_trace
    )

    # Linha preta do traço
    ax_wiggle.plot(
        wiggle_x,
        times_array,
        color="black",
        linewidth=0.8,
    )

    # Preenchimento preto dos lóbulos positivos
    ax_wiggle.fill_betweenx(
        times_array,
        offset,
        wiggle_x,
        where=(scaled_trace >= 0),
        interpolate=True,
        color="black",
        alpha=1.0,
    )


# --------------------------------------------------
# Eixos do wiggle
# --------------------------------------------------

ax_wiggle.set_xlim(
    offsets_array[0] - trace_spacing,
    offsets_array[-1] + trace_spacing
)

# Tempo crescendo para baixo
ax_wiggle.set_ylim(
    times_array[-1],
    times_array[0]
)

ax_wiggle.grid(
    alpha=0.15
)

# --------------------------------------------------
# Ajustes finais e exibição
# --------------------------------------------------

plt.tight_layout(
    rect=[0, 0, 1, 0.96]
)

plt.show()