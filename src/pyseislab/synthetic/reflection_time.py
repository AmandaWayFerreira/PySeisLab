import math


def homogeneous_reflection_time(depth, vp, offset):
    """
    Calcula o tempo de trânsito de uma reflexão em um refletor
    horizontal, considerando um meio homogêneo e isotrópico.

    Parameters
    ----------
    depth : float
        Profundidade do refletor, em metros.

    vp : float
        Velocidade da onda P, em m/s.

    offset : float
        Offset completo fonte-receptor, em metros.

    Returns
    -------
    float
        Tempo de trânsito de ida e volta, em segundos.
    """

    if vp <= 0:
        raise ValueError("Vp deve ser maior que zero.")

    if depth < 0:
        raise ValueError(
            "A profundidade do refletor não pode ser negativa."
        )

    half_offset = offset / 2

    path_length = 2 * math.sqrt(
        depth**2 + half_offset**2
    )

    return path_length / vp