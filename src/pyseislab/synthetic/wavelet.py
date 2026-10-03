import math


def ricker_amplitude(time, frequency):
    """
    Calcula a amplitude da wavelet de Ricker
    em um determinado instante de tempo.

    Parameters
    ----------
    time : float
        Tempo relativo ao centro da wavelet, em segundos.

    frequency : float
        Frequência dominante da wavelet, em Hz.

    Returns
    -------
    float
        Amplitude da wavelet no instante especificado.
    """

    if frequency <= 0:
        raise ValueError(
            "A frequência deve ser maior que zero."
        )

    argument = (
        math.pi
        * frequency
        * time
    )

    return (
        1.0 - 2.0 * argument ** 2
    ) * math.exp(
        -argument ** 2
    )

def ricker_wavelet(
    frequency,
    dt,
    duration
):
    """
    Gera uma wavelet de Ricker amostrada e centrada
    em t = 0.

    Parameters
    ----------
    frequency : float
        Frequência dominante, em Hz.

    dt : float
        Intervalo de amostragem, em segundos.

    duration : float
        Duração total aproximada da wavelet, em segundos.

    Returns
    -------
    tuple
        (times, amplitudes), onde ambos são listas.
    """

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

    half_samples = int(
        round(
            duration / (2.0 * dt)
        )
    )

    times = [
        sample * dt
        for sample in range(
            -half_samples,
            half_samples + 1
        )
    ]

    amplitudes = [
        ricker_amplitude(
            time=time,
            frequency=frequency
        )
        for time in times
    ]

    return times, amplitudes