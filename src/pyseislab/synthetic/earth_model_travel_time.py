from pyseislab.synthetic.cmp_travel_time import homogeneous_cmp_travel_times
from pyseislab.geology.geometry import HorizontalGeometry

def first_reflector_parameters(earth_model, x):
    """
    Obtém os parâmetros necessários para calcular a reflexão
    na base da primeira camada de um EarthModel.

    Esta primeira versão considera uma camada com interfaces
    horizontais.

    Parameters
    ----------
    earth_model : EarthModel
        Modelo geológico.

    x : float
        Coordenada horizontal onde a profundidade do refletor
        será avaliada.

    Returns
    -------
    tuple
        depth, vp
    """

    first_layer = earth_model.layers[0]

    if not isinstance(first_layer.top.geometry, HorizontalGeometry):
        raise ValueError(
            "O solver analítico requer uma interface superior horizontal."
        )

    if not isinstance(first_layer.bottom.geometry, HorizontalGeometry):
        raise ValueError(
            "O solver analítico requer um refletor horizontal."
        )

    top_depth = first_layer.top.z(x)
    bottom_depth = first_layer.bottom.z(x)

    depth = bottom_depth - top_depth
    vp = first_layer.material.vp

    return depth, vp

def first_reflector_cmp_travel_times(earth_model, gather):
    """
    Calcula os tempos de reflexão de um CMP para a base
    da primeira camada de um EarthModel homogêneo e horizontal.

    Esta primeira versão utiliza a solução analítica para
    uma camada isotrópica homogênea.
    """

    depth, vp = first_reflector_parameters(
        earth_model=earth_model,
        x=gather.midpoint
    )

    return homogeneous_cmp_travel_times(
        gather=gather,
        depth=depth,
        vp=vp
    )