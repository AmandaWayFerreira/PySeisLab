import math


def hyperbolic_moveout_time(t0, offset, velocity):
    """
    Calcula o tempo de trânsito hiperbólico para um
    determinado tempo de zero-offset, offset e velocidade.

    Parameters
    ----------
    t0 : float
        Tempo de trânsito em zero-offset, em segundos.

    offset : float
        Offset fonte-receptor, em metros.

    velocity : float
        Velocidade NMO, em m/s.

    Returns
    -------
    float
        Tempo de trânsito no offset especificado, em segundos.
    """

    if t0 < 0:
        raise ValueError(
            "t0 não pode ser negativo."
        )

    if velocity <= 0:
        raise ValueError(
            "A velocidade deve ser maior que zero."
        )

    return math.sqrt(
        t0**2
        + (offset**2 / velocity**2)
    )

def nmo_input_time(t0, offset, velocity):
    """
    Calcula o tempo no traço original que deve ser
    amostrado para realizar a correção NMO.

    Parameters
    ----------
    t0 : float
        Tempo após a correção NMO.

    offset : float
        Offset fonte-receptor, em metros.

    velocity : float
        Velocidade NMO, em m/s.

    Returns
    -------
    float
        Tempo correspondente no traço original.
    """

    return hyperbolic_moveout_time(
        t0=t0,
        offset=offset,
        velocity=velocity,
    )

def linear_interpolate_trace(trace, time, dt):
    """
    Interpola linearmente a amplitude de um traço
    sísmico em um determinado tempo.

    Parameters
    ----------
    trace : sequence
        Amostras de amplitude do traço.

    time : float
        Tempo no qual a amplitude será estimada,
        em segundos.

    dt : float
        Intervalo de amostragem, em segundos.

    Returns
    -------
    float
        Amplitude interpolada.
    """

    if dt <= 0:
        raise ValueError(
            "dt deve ser maior que zero."
        )

    if time < 0:
        raise ValueError(
            "O tempo não pode ser negativo."
        )

    sample_position = time / dt

    lower_index = int(sample_position)
    fraction = sample_position - lower_index

    if lower_index >= len(trace):
        raise ValueError(
            "O tempo solicitado está fora do traço."
        )

    # Tempo exatamente sobre uma amostra
    if fraction == 0:
        return trace[lower_index]

    upper_index = lower_index + 1

    if upper_index >= len(trace):
        raise ValueError(
            "O tempo solicitado está fora do traço."
        )

    lower_amplitude = trace[lower_index]
    upper_amplitude = trace[upper_index]

    return (
        lower_amplitude
        + fraction
        * (upper_amplitude - lower_amplitude)
    )

def nmo_correct_trace(trace, offset, velocity, dt):
    """
    Aplica correção NMO a um único traço sísmico.

    Parameters
    ----------
    trace : sequence
        Amostras do traço sísmico original.

    offset : float
        Offset fonte-receptor, em metros.

    velocity : float
        Velocidade NMO, em m/s.

    dt : float
        Intervalo de amostragem, em segundos.

    Returns
    -------
    list
        Traço corrigido por NMO.
    """

    if dt <= 0:
        raise ValueError(
            "dt deve ser maior que zero."
        )

    corrected_trace = []

    for sample_index in range(len(trace)):

        t0 = sample_index * dt

        input_time = nmo_input_time(
            t0=t0,
            offset=offset,
            velocity=velocity,
        )

        try:
            amplitude = linear_interpolate_trace(
                trace=trace,
                time=input_time,
                dt=dt,
            )

        except ValueError:
            amplitude = 0.0

        corrected_trace.append(amplitude)

    return corrected_trace

def nmo_correct_cmp(traces, offsets, velocity, dt):
    """
    Aplica correção NMO a todos os traços de um CMP.

    Parameters
    ----------
    traces : sequence
        Conjunto de traços sísmicos.

    offsets : sequence
        Offset correspondente a cada traço, em metros.

    velocity : float
        Velocidade NMO, em m/s.

    dt : float
        Intervalo de amostragem, em segundos.

    Returns
    -------
    list
        CMP corrigido por NMO.
    """

    if len(traces) != len(offsets):
        raise ValueError(
            "O número de traços deve ser igual "
            "ao número de offsets."
        )

    corrected_traces = []

    for trace, offset in zip(traces, offsets):

        corrected_trace = nmo_correct_trace(
            trace=trace,
            offset=offset,
            velocity=velocity,
            dt=dt,
        )

        corrected_traces.append(
            corrected_trace
        )

    return corrected_traces