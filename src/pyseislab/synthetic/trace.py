from pyseislab.synthetic.wavelet import ricker_amplitude


from pyseislab.raytracing.layered import (
    internal_reflection_times_from_earth_model,
)

from pyseislab.synthetic.reflectivity import (
    reflection_coefficients_from_earth_model,
)


def single_ricker_event_trace(
    reflection_time,
    amplitude,
    frequency,
    dt,
    duration
):
    """
    Gera um traço sísmico contendo um único evento
    representado por uma wavelet de Ricker.

    Parameters
    ----------
    reflection_time : float
        Tempo de chegada da reflexão, em segundos.

    amplitude : float
        Amplitude do evento.

    frequency : float
        Frequência dominante da Ricker, em Hz.

    dt : float
        Intervalo de amostragem do traço, em segundos.

    duration : float
        Duração total do traço, em segundos.

    Returns
    -------
    tuple
        (times, amplitudes)
    """

    if reflection_time < 0:
        raise ValueError(
            "O tempo de reflexão não pode ser negativo."
        )

    if frequency <= 0:
        raise ValueError(
            "A frequência deve ser maior que zero."
        )

    if dt <= 0:
        raise ValueError(
            "dt deve ser maior que zero."
        )

    if duration <= 0:
        raise ValueError(
            "A duração deve ser maior que zero."
        )

    number_of_samples = (
        int(round(duration / dt)) + 1
    )

    times = [
        sample * dt
        for sample in range(number_of_samples)
    ]

    amplitudes = [
        amplitude
        * ricker_amplitude(
            time=time - reflection_time,
            frequency=frequency
        )
        for time in times
    ]

    return times, amplitudes

def multiple_ricker_events_trace(
    reflection_times,
    amplitudes,
    frequency,
    dt,
    duration
):
    """
    Gera um traço sísmico contendo múltiplos eventos
    representados por wavelets de Ricker.

    Parameters
    ----------
    reflection_times : sequence of float
        Tempos de chegada das reflexões, em segundos.

    amplitudes : sequence of float
        Amplitudes dos eventos.

    frequency : float
        Frequência dominante da Ricker, em Hz.

    dt : float
        Intervalo de amostragem do traço, em segundos.

    duration : float
        Duração total do traço, em segundos.

    Returns
    -------
    tuple
        (times, trace_amplitudes)
    """

    if len(reflection_times) != len(amplitudes):
        raise ValueError(
            "Cada tempo de reflexão deve possuir uma amplitude."
        )

    if frequency <= 0:
        raise ValueError(
            "A frequência deve ser maior que zero."
        )

    if dt <= 0:
        raise ValueError(
            "dt deve ser maior que zero."
        )

    if duration <= 0:
        raise ValueError(
            "A duração deve ser maior que zero."
        )

    if any(
        reflection_time < 0
        for reflection_time in reflection_times
    ):
        raise ValueError(
            "Os tempos de reflexão não podem ser negativos."
        )

    number_of_samples = (
        int(round(duration / dt)) + 1
    )

    times = [
        sample * dt
        for sample in range(number_of_samples)
    ]

    trace_amplitudes = []

    for time in times:
        sample_amplitude = 0.0

        for reflection_time, amplitude in zip(
            reflection_times,
            amplitudes
        ):
            sample_amplitude += (
                amplitude
                * ricker_amplitude(
                    time=time - reflection_time,
                    frequency=frequency
                )
            )

        trace_amplitudes.append(
            sample_amplitude
        )

    return times, trace_amplitudes

def synthetic_trace_from_earth_model(
    earth_model,
    offset,
    x,
    frequency,
    dt,
    duration
):
    """
    Gera um traço sísmico sintético a partir de um
    EarthModel horizontal e isotrópico.

    Os tempos dos eventos são obtidos por ray tracing
    e suas amplitudes pelos coeficientes de reflexão
    acústica em incidência normal.

    Parameters
    ----------
    earth_model : EarthModel
        Modelo geológico.

    offset : float
        Offset fonte-receptor, em metros.

    x : float
        Coordenada horizontal usada para avaliar
        o modelo.

    frequency : float
        Frequência dominante da Ricker, em Hz.

    dt : float
        Intervalo de amostragem, em segundos.

    duration : float
        Duração total do traço, em segundos.

    Returns
    -------
    tuple
        (times, amplitudes)
    """

    reflection_times = (
        internal_reflection_times_from_earth_model(
            earth_model=earth_model,
            offset=offset,
            x=x
        )
    )

    reflection_coefficients = (
        reflection_coefficients_from_earth_model(
            earth_model=earth_model
        )
    )

    if (
        len(reflection_times)
        != len(reflection_coefficients)
    ):
        raise ValueError(
            "O número de tempos de reflexão deve ser "
            "igual ao número de coeficientes de reflexão."
        )

    return multiple_ricker_events_trace(
        reflection_times=reflection_times,
        amplitudes=reflection_coefficients,
        frequency=frequency,
        dt=dt,
        duration=duration
    )

