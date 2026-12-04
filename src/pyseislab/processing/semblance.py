from pyseislab.processing.nmo import (
    hyperbolic_moveout_time,
    linear_interpolate_trace,
)


def semblance(amplitudes):
    """
    Calcula o semblance de um conjunto de amplitudes.

    Parameters
    ----------
    amplitudes : sequence
        Amplitudes obtidas em diferentes traços
        ao longo de uma trajetória de moveout.

    Returns
    -------
    float
        Valor de semblance entre 0 e 1.
    """

    if len(amplitudes) == 0:
        raise ValueError(
            "É necessário fornecer pelo menos uma amplitude."
        )

    numerator = sum(amplitudes) ** 2

    denominator = (
        len(amplitudes)
        * sum(
            amplitude ** 2
            for amplitude in amplitudes
        )
    )

    if denominator == 0:
        return 0.0

    return numerator / denominator

def semblance_at_time_velocity(
    traces,
    offsets,
    t0,
    velocity,
    dt,
):
    """
    Calcula o semblance para um par específico
    de tempo zero-offset e velocidade.

    Parameters
    ----------
    traces : sequence
        Traços do CMP.

    offsets : sequence
        Offsets correspondentes aos traços, em metros.

    t0 : float
        Tempo zero-offset, em segundos.

    velocity : float
        Velocidade NMO candidata, em m/s.

    dt : float
        Intervalo de amostragem, em segundos.

    Returns
    -------
    float
        Valor de semblance para o par (t0, velocity).
    """

    if len(traces) != len(offsets):
        raise ValueError(
            "O número de traços deve ser igual "
            "ao número de offsets."
        )

    amplitudes = []

    for trace, offset in zip(
        traces,
        offsets,
    ):

        time = hyperbolic_moveout_time(
            t0=t0,
            offset=offset,
            velocity=velocity,
        )

        try:
            amplitude = linear_interpolate_trace(
                trace=trace,
                time=time,
                dt=dt,
            )

        except ValueError:
            continue

        amplitudes.append(
            amplitude
        )

    if len(amplitudes) == 0:
        return 0.0

    return semblance(
        amplitudes
    )

def windowed_semblance_at_time_velocity(
    traces,
    offsets,
    t0,
    velocity,
    dt,
    half_window=2,
):
    """
    Calcula o semblance usando uma janela temporal
    ao redor da trajetória hiperbólica de NMO.

    Parameters
    ----------
    traces : sequence
        Traços do CMP.

    offsets : sequence
        Offsets correspondentes aos traços, em metros.

    t0 : float
        Tempo zero-offset, em segundos.

    velocity : float
        Velocidade NMO candidata, em m/s.

    dt : float
        Intervalo de amostragem, em segundos.

    half_window : int
        Número de amostras utilizadas de cada lado
        da trajetória central.

        Exemplo:
        half_window = 2

        produz uma janela com 5 amostras:

        [-2, -1, 0, +1, +2]

    Returns
    -------
    float
        Valor de semblance entre 0 e 1.
    """

    if len(traces) != len(offsets):
        raise ValueError(
            "O número de traços deve ser igual "
            "ao número de offsets."
        )

    if half_window < 0:
        raise ValueError(
            "half_window não pode ser negativo."
        )

    numerator = 0.0
    denominator_energy = 0.0

    valid_trace_count = 0

    # ----------------------------------------------
    # Tempos centrais previstos pela hipérbole
    # ----------------------------------------------

    moveout_times = []

    for offset in offsets:

        time = hyperbolic_moveout_time(
            t0=t0,
            offset=offset,
            velocity=velocity,
        )

        moveout_times.append(time)

    # ----------------------------------------------
    # Verifica quais traços possuem toda a janela
    # disponível.
    # ----------------------------------------------

    valid_traces = []

    for trace, time in zip(
        traces,
        moveout_times,
    ):

        first_time = (
            time - half_window * dt
        )

        last_time = (
            time + half_window * dt
        )

        trace_last_time = (
            (len(trace) - 1) * dt
        )

        if (
            first_time >= 0.0
            and last_time <= trace_last_time
        ):
            valid_traces.append(
                (trace, time)
            )

    valid_trace_count = len(
        valid_traces
    )

    if valid_trace_count == 0:
        return 0.0

    # ----------------------------------------------
    # Percorre a janela temporal
    # ----------------------------------------------

    for window_index in range(
        -half_window,
        half_window + 1,
    ):

        time_shift = (
            window_index * dt
        )

        amplitude_sum = 0.0
        energy_sum = 0.0

        for trace, center_time in valid_traces:

            sample_time = (
                center_time
                + time_shift
            )

            amplitude = linear_interpolate_trace(
                trace=trace,
                time=sample_time,
                dt=dt,
            )

            amplitude_sum += amplitude

            energy_sum += (
                amplitude ** 2
            )

        numerator += (
            amplitude_sum ** 2
        )

        denominator_energy += (
            energy_sum
        )

    denominator = (
        valid_trace_count
        * denominator_energy
    )

    if denominator == 0.0:
        return 0.0

    return numerator / denominator

def semblance_velocity_scan(
    traces,
    offsets,
    t0,
    velocities,
    dt,
):
    """
    Calcula o semblance para várias velocidades
    candidatas em um mesmo tempo zero-offset.

    Parameters
    ----------
    traces : sequence
        Traços do CMP.

    offsets : sequence
        Offsets correspondentes aos traços.

    t0 : float
        Tempo zero-offset, em segundos.

    velocities : sequence
        Velocidades NMO candidatas, em m/s.

    dt : float
        Intervalo de amostragem, em segundos.

    Returns
    -------
    list
        Valores de semblance correspondentes
        às velocidades candidatas.
    """

    if len(velocities) == 0:
        raise ValueError(
            "É necessário fornecer pelo menos uma velocidade."
        )

    values = []

    for velocity in velocities:

        value = semblance_at_time_velocity(
            traces=traces,
            offsets=offsets,
            t0=t0,
            velocity=velocity,
            dt=dt,
        )

        values.append(value)

    return values

def semblance_panel(
    traces,
    offsets,
    times,
    velocities,
    dt,
):
    """
    Calcula um painel de semblance em função
    do tempo zero-offset e da velocidade NMO.

    Parameters
    ----------
    traces : sequence
        Traços do CMP.

    offsets : sequence
        Offsets correspondentes aos traços.

    times : sequence
        Tempos zero-offset a serem analisados.

    velocities : sequence
        Velocidades NMO candidatas, em m/s.

    dt : float
        Intervalo de amostragem, em segundos.

    Returns
    -------
    list
        Matriz de semblance organizada como
        [tempo][velocidade].
    """

    if len(times) == 0:
        raise ValueError(
            "É necessário fornecer pelo menos um tempo."
        )

    if len(velocities) == 0:
        raise ValueError(
            "É necessário fornecer pelo menos uma velocidade."
        )

    panel = []

    for t0 in times:

        values = semblance_velocity_scan(
            traces=traces,
            offsets=offsets,
            t0=t0,
            velocities=velocities,
            dt=dt,
        )

        panel.append(values)

    return panel

def windowed_semblance_panel(
    traces,
    offsets,
    times,
    velocities,
    dt,
    half_window=2,
):
    """
    Calcula um painel de semblance com janela temporal.

    Parameters
    ----------
    traces : sequence
        Traços do CMP.

    offsets : sequence
        Offsets correspondentes aos traços, em metros.

    times : sequence
        Tempos zero-offset analisados, em segundos.

    velocities : sequence
        Velocidades NMO candidatas, em m/s.

    dt : float
        Intervalo de amostragem, em segundos.

    half_window : int
        Número de amostras de cada lado da trajetória
        central.

    Returns
    -------
    list
        Matriz de semblance organizada como
        [tempo][velocidade].
    """

    if len(times) == 0:
        raise ValueError(
            "É necessário fornecer pelo menos um tempo."
        )

    if len(velocities) == 0:
        raise ValueError(
            "É necessário fornecer pelo menos uma velocidade."
        )

    if half_window < 0:
        raise ValueError(
            "half_window não pode ser negativo."
        )

    panel = []

    for t0 in times:

        row = []

        for velocity in velocities:

            value = windowed_semblance_at_time_velocity(
                traces=traces,
                offsets=offsets,
                t0=t0,
                velocity=velocity,
                dt=dt,
                half_window=half_window,
            )

            row.append(value)

        panel.append(row)

    return panel

def pick_semblance_maximum(
    panel,
    times,
    velocities,
    time_min=None,
    time_max=None,
    velocity_min=None,
    velocity_max=None,
):
    """
    Encontra o máximo de semblance dentro de uma
    região especificada do painel.

    Returns
    -------
    tuple
        (picked_time, picked_velocity, picked_semblance)
    """

    if len(panel) != len(times):
        raise ValueError(
            "O número de linhas do painel deve ser "
            "igual ao número de tempos."
        )

    best_value = None
    best_time = None
    best_velocity = None

    for time_index, t0 in enumerate(times):

        if time_min is not None and t0 < time_min:
            continue

        if time_max is not None and t0 > time_max:
            continue

        row = panel[time_index]

        if len(row) != len(velocities):
            raise ValueError(
                "Cada linha do painel deve ter o mesmo "
                "número de elementos que velocities."
            )

        for velocity_index, velocity in enumerate(
            velocities
        ):

            if (
                velocity_min is not None
                and velocity < velocity_min
            ):
                continue

            if (
                velocity_max is not None
                and velocity > velocity_max
            ):
                continue

            value = row[velocity_index]

            if (
                best_value is None
                or value > best_value
            ):
                best_value = value
                best_time = t0
                best_velocity = velocity

    if best_value is None:
        raise ValueError(
            "Nenhum ponto do painel está dentro "
            "da região especificada."
        )

    return (
        best_time,
        best_velocity,
        best_value,
    )