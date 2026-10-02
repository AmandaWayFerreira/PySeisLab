from pyseislab.synthetic.reflection_time import homogeneous_reflection_time


def homogeneous_cmp_travel_times(gather, depth, vp):
    """
    Calcula os tempos de reflexão para todos os pares
    fonte-receptor de um CMP gather em um meio
    homogêneo e isotrópico.

    Parameters
    ----------
    gather : CMPGather
        Geometria do CMP.

    depth : float
        Profundidade do refletor, em metros.

    vp : float
        Velocidade da onda P, em m/s.

    Returns
    -------
    list
        Tempos de reflexão, em segundos.
    """

    return [
        homogeneous_reflection_time(
            depth=depth,
            vp=vp,
            offset=pair.offset
        )
        for pair in gather.pairs
    ]