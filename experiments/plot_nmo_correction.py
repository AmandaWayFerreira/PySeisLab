import matplotlib.pyplot as plt
import numpy as np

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

from pyseislab.processing.nmo import (
    nmo_correct_cmp,
)


# --------------------------------------------------
# Modelo geológico
# --------------------------------------------------

surface = Interface(
    "Surface",
    0,
    3000,
    HorizontalGeometry(0),
)

interface1 = Interface(
    "Interface 1",
    0,
    3000,
    HorizontalGeometry(500),
)

interface2 = Interface(
    "Interface 2",
    0,
    3000,
    HorizontalGeometry(1000),
)

bottom = Interface(
    "Bottom",
    0,
    3000,
    HorizontalGeometry(1500),
)

material1 = Material(
    2000,
    1000,
    2200,
)

material2 = Material(
    2500,
    1250,
    2300,
)

material3 = Material(
    3000,
    1500,
    2400,
)

model = EarthModel([
    Layer(
        "Layer 1",
        surface,
        interface1,
        material1,
    ),
    Layer(
        "Layer 2",
        interface1,
        interface2,
        material2,
    ),
    Layer(
        "Layer 3",
        interface2,
        bottom,
        material3,
    ),
])


# --------------------------------------------------
# Aquisição CMP
# --------------------------------------------------

offsets = list(
    range(
        0,
        2001,
        50,
    )
)

acquisition = CMPAcquisition(
    midpoint=1500,
    offsets=offsets,
)

gather = acquisition.create_gather()


# --------------------------------------------------
# Geração do CMP sintético
# --------------------------------------------------

dt = 0.002

times, offsets, traces = (
    synthetic_cmp_from_earth_model(
        earth_model=model,
        cmp_gather=gather,
        frequency=25.0,
        dt=dt,
        duration=2.0,
    )
)


# --------------------------------------------------
# Correção NMO
# --------------------------------------------------

nmo_velocity = 2000.0

corrected_traces = nmo_correct_cmp(
    traces=traces,
    offsets=offsets,
    velocity=nmo_velocity,
    dt=dt,
)


# --------------------------------------------------
# Preparação dos dados
# --------------------------------------------------

original_data = np.array(traces).T
corrected_data = np.array(corrected_traces).T

times_array = np.array(times)
offsets_array = np.array(offsets)

max_amplitude = max(
    np.max(np.abs(original_data)),
    np.max(np.abs(corrected_data)),
)


# --------------------------------------------------
# Comparação visual
# --------------------------------------------------

fig, (ax_original, ax_corrected) = plt.subplots(
    1,
    2,
    figsize=(14, 8),
    sharey=True,
)

fig.suptitle(
    "Correção NMO - Meio Isotrópico",
    fontsize=16,
)


# CMP original

ax_original.imshow(
    original_data,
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

ax_original.set_title(
    "CMP Original"
)

ax_original.set_xlabel(
    "Offset (m)"
)

ax_original.set_ylabel(
    "Tempo (s)"
)

ax_original.xaxis.set_label_position("top")
ax_original.xaxis.tick_top()


# CMP corrigido

image = ax_corrected.imshow(
    corrected_data,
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

ax_corrected.set_title(
    "NMO - V = 2000 m/s"
)

ax_corrected.set_xlabel(
    "Offset (m)"
)

ax_corrected.xaxis.set_label_position("top")
ax_corrected.xaxis.tick_top()

ax_corrected.tick_params(
    axis="y",
    labelleft=True,
)

colorbar = fig.colorbar(
    image,
    ax=[ax_original, ax_corrected],
    pad=0.02,
)

colorbar.set_label(
    "Amplitude"
)

plt.show()