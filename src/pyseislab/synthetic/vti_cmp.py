import numpy as np

from pyseislab.raytracing.vti_layered import (
    mixed_reflection_traveltime_curve,
)


def generate_mixed_vti_cmp(
    offsets,
    time_axis,
    iso_thickness,
    iso_velocity,
    vti_thickness,
    vti_material,
    frequency=25.0,
):
    """
    Gera um CMP sintetico com um evento refletido
    na base de uma camada VTI.

    Os tempos sao calculados pelo solver de raios.

    Returns
    -------
    numpy.ndarray
        Matriz CMP com formato
        (numero de amostras, numero de offsets).
    """

    offsets = np.asarray(offsets, dtype=float)
    time_axis = np.asarray(time_axis, dtype=float)

    if frequency <= 0.0:
        raise ValueError(
            "frequency deve ser positiva."
        )

    traveltimes = mixed_reflection_traveltime_curve(
        offsets=offsets,
        iso_thickness=iso_thickness,
        iso_velocity=iso_velocity,
        vti_thickness=vti_thickness,
        vti_material=vti_material,
    )

    cmp = np.zeros(
        (len(time_axis), len(offsets)),
        dtype=float,
    )

    for j, t_reflection in enumerate(traveltimes):

        tau = time_axis - t_reflection

        argument = (
            np.pi * frequency * tau
        ) ** 2

        cmp[:, j] = (
            (1.0 - 2.0 * argument)
            * np.exp(-argument)
        )

    return cmp

def generate_three_layer_vti_cmp(
    offsets,
    time_axis,
    iso_thickness,
    iso_velocity,
    vti_thickness,
    vti_material,
    frequency=25.0,
    amplitude_first=1.0,
    amplitude_second=0.7,
):
    """
    Gera um CMP sintetico com duas reflexoes primarias.

    Modelo:
        Camada 1: isotropica
        Camada 2: VTI
        Camada 3: semiespaco isotropico

    Os tempos da segunda reflexao sao calculados
    pelo solver de raios VTI.

    Returns
    -------
    numpy.ndarray
        CMP com formato (nt, nx).
    """

    from pyseislab.raytracing.vti_layered import (
        three_layer_reflection_traveltimes,
    )

    offsets = np.asarray(offsets, dtype=float)
    time_axis = np.asarray(time_axis, dtype=float)

    if frequency <= 0.0:
        raise ValueError(
            "A frequencia deve ser positiva."
        )

    first_times, second_times = (
        three_layer_reflection_traveltimes(
            offsets=offsets,
            iso_thickness=iso_thickness,
            iso_velocity=iso_velocity,
            vti_thickness=vti_thickness,
            vti_material=vti_material,
        )
    )

    cmp = np.zeros(
        (len(time_axis), len(offsets)),
        dtype=float,
    )

    for j in range(len(offsets)):

        # Primeira reflexao
        tau1 = time_axis - first_times[j]

        arg1 = (np.pi * frequency * tau1) ** 2

        wavelet1 = (
            (1.0 - 2.0 * arg1)
            * np.exp(-arg1)
        )

        # Segunda reflexao
        tau2 = time_axis - second_times[j]

        arg2 = (np.pi * frequency * tau2) ** 2

        wavelet2 = (
            (1.0 - 2.0 * arg2)
            * np.exp(-arg2)
        )

        # Superposicao dos eventos
        cmp[:, j] = (
            amplitude_first * wavelet1
            + amplitude_second * wavelet2
        )

    return cmp
