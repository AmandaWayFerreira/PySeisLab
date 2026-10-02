from pyseislab.raytracing.ray import Ray
from pyseislab.synthetic.earth_model_travel_time import (first_reflector_parameters,
)
from pyseislab.raytracing.reflection_point import (find_horizontal_reflection_point, find_horizontal_reflection_point_golden,
)


def horizontal_reflection_ray(pair, depth):
    """
    Constrói o raio de reflexão para um refletor horizontal
    em um meio homogêneo e isotrópico.

    Parameters
    ----------
    pair : SourceReceiverPair
        Par fonte-receptor.

    depth : float
        Profundidade do refletor.

    Returns
    -------
    Ray
        Caminho fonte -> ponto de reflexão -> receptor.
    """

    if depth < 0:
        raise ValueError(
            "A profundidade do refletor não pode ser negativa."
        )

    reflection_x = pair.midpoint

    reflection_point = (
        reflection_x,
        depth
    )

    points = [
        (pair.source.x, pair.source.z),
        reflection_point,
        (pair.receiver.x, pair.receiver.z),
    ]

    return Ray(points)

def first_reflector_ray(earth_model, pair):
    """
    Constrói o raio refletido na base da primeira camada
    de um EarthModel horizontal.
    """

    depth, _ = first_reflector_parameters(
        earth_model=earth_model,
        x=pair.midpoint
    )

    return horizontal_reflection_ray(
        pair=pair,
        depth=depth
    )

def first_reflector_travel_time(earth_model, pair):
    """
    Calcula o tempo de trânsito do raio refletido na base
    da primeira camada de um EarthModel horizontal,
    homogêneo e isotrópico.
    """

    depth, vp = first_reflector_parameters(
        earth_model=earth_model,
        x=pair.midpoint
    )

    ray = horizontal_reflection_ray(
        pair=pair,
        depth=depth
    )

    return ray.travel_time(
        velocity=vp
    )

def numerical_horizontal_reflection_ray(
    pair,
    depth,
):
    """
    Constrói um raio de reflexão usando uma busca numérica
    para determinar o ponto de reflexão.
    """

    reflection_point = find_horizontal_reflection_point_golden(
        source=pair.source,
        receiver=pair.receiver,
        depth=depth,
    )

    points = [
        (pair.source.x, pair.source.z),
        reflection_point,
        (pair.receiver.x, pair.receiver.z),
    ]

    return Ray(points)

def numerical_first_reflector_ray(
    earth_model,
    pair
):
    """
    Constrói numericamente o raio refletido na base
    da primeira camada de um EarthModel horizontal.

    O ponto de reflexão é determinado por otimização
    numérica, e não diretamente pelo midpoint.
    """

    depth, _ = first_reflector_parameters(
        earth_model=earth_model,
        x=pair.midpoint
    )

    return numerical_horizontal_reflection_ray(
        pair=pair,
        depth=depth
    )

def numerical_first_reflector_travel_time(
    earth_model,
    pair
):
    """
    Calcula numericamente o tempo de trânsito do raio
    refletido na base da primeira camada de um
    EarthModel horizontal, homogêneo e isotrópico.
    """

    depth, vp = first_reflector_parameters(
        earth_model=earth_model,
        x=pair.midpoint
    )

    ray = numerical_horizontal_reflection_ray(
        pair=pair,
        depth=depth
    )

    return ray.travel_time(
        velocity=vp
    )