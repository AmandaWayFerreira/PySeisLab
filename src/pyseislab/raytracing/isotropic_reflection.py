
import numpy as np


def pp_reflection_time(offset, depth, vp):
    """
    Tempo de reflexão P-P em uma interface
    horizontal e meio isotrópico.

    offset: afastamento em metros
    depth: profundidade em metros
    vp: velocidade P em m/s

    Retorna o tempo em segundos.
    """

    if offset < 0:
        raise ValueError("Offset não pode ser negativo")

    if depth <= 0 or vp <= 0:
        raise ValueError(
            "Profundidade e velocidade devem ser positivas"
        )

    # Coordenadas da fonte e receptor
    source = np.array([0.0, 0.0])
    receiver = np.array([offset, 0.0])

    # Ponto de reflexão na interface horizontal
    reflection = np.array([offset / 2.0, depth])

    # Comprimentos dos segmentos do raio
    length_down = np.linalg.norm(reflection - source)
    length_up = np.linalg.norm(receiver - reflection)

    return (length_down + length_up) / vp
