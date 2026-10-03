from pyseislab.synthetic.trace import (
    synthetic_trace_from_earth_model,
)


def synthetic_cmp_from_earth_model(
    earth_model,
    cmp_gather,
    frequency,
    dt,
    duration
):
    """
    Gera um CMP sintético a partir de um EarthModel
    e de uma geometria CMP.

    Parameters
    ----------
    earth_model : EarthModel
        Modelo geológico horizontal e isotrópico.

    cmp_gather : CMPGather
        Conjunto de pares fonte-receptor associados
        ao mesmo common midpoint.

    frequency : float
        Frequência dominante da Ricker, em Hz.

    dt : float
        Intervalo de amostragem, em segundos.

    duration : float
        Duração total dos traços, em segundos.

    Returns
    -------
    tuple
        (times, offsets, traces)

        times:
            Amostras temporais dos traços.

        offsets:
            Offset correspondente a cada traço.

        traces:
            Lista contendo os traços sísmicos.
    """

    offsets = cmp_gather.offsets()

    traces = []
    times = None

    for pair in cmp_gather.pairs:
        trace_times, trace_amplitudes = (
            synthetic_trace_from_earth_model(
                earth_model=earth_model,
                offset=pair.offset,
                x=cmp_gather.midpoint,
                frequency=frequency,
                dt=dt,
                duration=duration
            )
        )

        if times is None:
            times = trace_times

        traces.append(
            trace_amplitudes
        )

    return times, offsets, traces