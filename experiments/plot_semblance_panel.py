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

from pyseislab.processing.semblance import (
    semblance_panel,
    windowed_semblance_panel,
    pick_semblance_maximum,
)


# ==================================================
# MODELO GEOLÓGICO
# ==================================================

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


# ==================================================
# AQUISIÇÃO CMP
# ==================================================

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


# ==================================================
# GERAÇÃO DO CMP
# ==================================================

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


# ==================================================
# MALHA DA ANÁLISE DE VELOCIDADE
# ==================================================

analysis_times = np.arange(
    0.10,
    1.51,
    0.01,
)

velocities = np.arange(
    1500.0,
    3001.0,
    25.0,
)


# ==================================================
# PAINÉIS DE SEMBLANCE
# ==================================================

point_panel = semblance_panel(
    traces=traces,
    offsets=offsets,
    times=analysis_times,
    velocities=velocities,
    dt=dt,
)

windowed_panel = windowed_semblance_panel(
    traces=traces,
    offsets=offsets,
    times=analysis_times,
    velocities=velocities,
    dt=dt,
    half_window=2,
)

point_panel_array = np.array(
    point_panel
)

windowed_panel_array = np.array(
    windowed_panel


)
# ==================================================
# PICKING DOS MÁXIMOS DE SEMBLANCE
# ==================================================

# Refletor 1
pick1_time, pick1_velocity, pick1_value = (
    pick_semblance_maximum(
        panel=windowed_panel,
        times=analysis_times,
        velocities=velocities,
        time_min=0.40,
        time_max=0.60,
        velocity_min=1700.0,
        velocity_max=2300.0,
    )
)

# Refletor 2
pick2_time, pick2_velocity, pick2_value = (
    pick_semblance_maximum(
        panel=windowed_panel,
        times=analysis_times,
        velocities=velocities,
        time_min=0.80,
        time_max=1.00,
        velocity_min=1900.0,
        velocity_max=2600.0,
    )
)


print()
print("PICKS DO SEMBLANCE COM JANELA")
print("--------------------------------")

print(
    f"Refletor 1: "
    f"t0 = {pick1_time:.3f} s | "
    f"V = {pick1_velocity:.1f} m/s | "
    f"S = {pick1_value:.3f}"
)

print(
    f"Refletor 2: "
    f"t0 = {pick2_time:.3f} s | "
    f"V = {pick2_velocity:.1f} m/s | "
    f"S = {pick2_value:.3f}"
)

# ==================================================
# DADOS DO CMP PARA VISUALIZAÇÃO
# ==================================================

cmp_data = np.array(traces).T

times_array = np.array(times)
offsets_array = np.array(offsets)

max_amplitude = np.max(
    np.abs(cmp_data)
)


# ==================================================
# REFERÊNCIAS TEÓRICAS
# ==================================================

# Primeiro refletor:
# t0 = 2h / V = 1000 / 2000 = 0.5 s

t0_reflector1 = 0.50
vrms_reflector1 = 2000.0


# Segundo refletor:
#
# Camada 1:
# tempo ida e volta = 1000 / 2000 = 0.5 s
#
# Camada 2:
# tempo ida e volta = 1000 / 2500 = 0.4 s

dt1 = 0.50
dt2 = 0.40

t0_reflector2 = (
    dt1 + dt2
)

vrms_reflector2 = np.sqrt(
    (
        (2000.0 ** 2) * dt1
        + (2500.0 ** 2) * dt2
    )
    /
    (dt1 + dt2)
)


print(
    "Referência teórica - refletor 1:"
)

print(
    f"t0 = {t0_reflector1:.3f} s, "
    f"Vrms = {vrms_reflector1:.1f} m/s"
)

print()

print(
    "Referência teórica - refletor 2:"
)

print(
    f"t0 = {t0_reflector2:.3f} s, "
    f"Vrms = {vrms_reflector2:.1f} m/s"
)


# ==================================================
# FIGURA
# ==================================================

fig, (
    ax_cmp,
    ax_point,
    ax_windowed,
) = plt.subplots(
    1,
    3,
    figsize=(20, 8),
)

fig.suptitle(
    "PySeisLab - Análise de Velocidade por Semblance",
    fontsize=16,
)


# ==================================================
# PAINEL 1 - CMP
# ==================================================

ax_cmp.imshow(
    cmp_data,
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

ax_cmp.set_title(
    "CMP Sintético"
)

ax_cmp.set_xlabel(
    "Offset (m)"
)

ax_cmp.set_ylabel(
    "Tempo (s)"
)

ax_cmp.xaxis.set_label_position("top")
ax_cmp.xaxis.tick_top()


# ==================================================
# PAINEL 2 - SEMBLANCE PONTUAL
# ==================================================

point_image = ax_point.imshow(
    point_panel_array,
    aspect="auto",
    origin="upper",
    cmap="viridis",
    extent=[
        velocities[0],
        velocities[-1],
        analysis_times[-1],
        analysis_times[0],
    ],
    vmin=0.0,
    vmax=1.0,
    interpolation="bilinear",
)

ax_point.set_title(
    "Semblance Pontual"
)

ax_point.set_xlabel(
    "Velocidade NMO (m/s)"
)

ax_point.set_ylabel(
    "Tempo zero-offset (s)"
)

ax_point.xaxis.set_label_position("top")
ax_point.xaxis.tick_top()


# ==================================================
# PAINEL 3 - SEMBLANCE COM JANELA
# ==================================================

windowed_image = ax_windowed.imshow(
    windowed_panel_array,
    aspect="auto",
    origin="upper",
    cmap="viridis",
    extent=[
        velocities[0],
        velocities[-1],
        analysis_times[-1],
        analysis_times[0],
    ],
    vmin=0.0,
    vmax=1.0,
    interpolation="bilinear",
)

ax_windowed.set_title(
    "Semblance com Janela"
)

ax_windowed.set_xlabel(
    "Velocidade NMO (m/s)"
)

ax_windowed.set_ylabel(
    "Tempo zero-offset (s)"
)

ax_windowed.xaxis.set_label_position("top")
ax_windowed.xaxis.tick_top()


# ==================================================
# REFERÊNCIAS TEÓRICAS
# ==================================================

for axis in (
    ax_point,
    ax_windowed,
):

    axis.plot(
        vrms_reflector1,
        t0_reflector1,
        marker="x",
        markersize=10,
        markeredgewidth=2,
        color="red",
        linestyle="None",
    )

    axis.plot(
        vrms_reflector2,
        t0_reflector2,
        marker="x",
        markersize=10,
        markeredgewidth=2,
        color="red",
        linestyle="None",
    )


# ==================================================
# PICKS OBTIDOS PELO SEMBLANCE COM JANELA
# ==================================================

ax_windowed.plot(
    pick1_velocity,
    pick1_time,
    marker="o",
    markersize=8,
    markerfacecolor="none",
    markeredgecolor="white",
    markeredgewidth=2,
    linestyle="None",
)

ax_windowed.plot(
    pick2_velocity,
    pick2_time,
    marker="o",
    markersize=8,
    markerfacecolor="none",
    markeredgecolor="white",
    markeredgewidth=2,
    linestyle="None",
)
# ==================================================
# COLORBAR
# ==================================================

colorbar = fig.colorbar(
    windowed_image,
    ax=[
        ax_point,
        ax_windowed,
    ],
    pad=0.02,
)

colorbar.set_label(
    "Semblance"
)


# ==================================================
# AJUSTES FINAIS
# ==================================================

plt.subplots_adjust(
    left=0.06,
    right=0.90,
    bottom=0.08,
    top=0.88,
    wspace=0.25,
)

plt.show()