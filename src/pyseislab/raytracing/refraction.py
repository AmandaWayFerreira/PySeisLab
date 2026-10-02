import math
from pyseislab.raytracing.ray import Ray
from pyseislab.raytracing.travel_time import ( two_layer_ray_travel_time, 
                                              )

def two_layer_refraction_travel_time(
    source,
    receiver,
    interface_depth,
    velocity1,
    velocity2,
    x
):
    """
    Calcula o tempo de trânsito para um caminho candidato
    que atravessa uma interface horizontal entre dois
    meios isotrópicos homogêneos.

    Parameters
    ----------
    source : Source
        Fonte localizada no primeiro meio.

    receiver : Receiver
        Receptor localizado no segundo meio.

    interface_depth : float
        Profundidade da interface horizontal.

    velocity1 : float
        Velocidade no primeiro meio.

    velocity2 : float
        Velocidade no segundo meio.

    x : float
        Coordenada horizontal do ponto onde o raio
        atravessa a interface.

    Returns
    -------
    float
        Tempo total de trânsito.
    """

    if velocity1 <= 0 or velocity2 <= 0:
        raise ValueError(
            "As velocidades devem ser maiores que zero."
        )

    interface_z = interface_depth

    length1 = math.sqrt(
        (x - source.x) ** 2
        + (interface_z - source.z) ** 2
    )

    length2 = math.sqrt(
        (receiver.x - x) ** 2
        + (receiver.z - interface_z) ** 2
    )

    time1 = length1 / velocity1
    time2 = length2 / velocity2

    return time1 + time2

def find_refraction_point_golden(
    source,
    receiver,
    interface_depth,
    velocity1,
    velocity2,
    xmin,
    xmax,
    tolerance=1e-8
):
    """
    Encontra numericamente o ponto onde o raio atravessa
    uma interface horizontal entre dois meios.

    A posição é determinada pela minimização do tempo
    total de trânsito usando busca da seção áurea.
    """

    if xmin >= xmax:
        raise ValueError(
            "xmin deve ser menor que xmax."
        )

    if tolerance <= 0:
        raise ValueError(
            "A tolerância deve ser maior que zero."
        )

    golden_ratio = (math.sqrt(5) - 1) / 2

    def travel_time(x):
        return two_layer_refraction_travel_time(
            source=source,
            receiver=receiver,
            interface_depth=interface_depth,
            velocity1=velocity1,
            velocity2=velocity2,
            x=x
        )

    a = xmin
    b = xmax

    c = b - golden_ratio * (b - a)
    d = a + golden_ratio * (b - a)

    while abs(b - a) > tolerance:
        if travel_time(c) < travel_time(d):
            b = d
            d = c
            c = b - golden_ratio * (b - a)
        else:
            a = c
            c = d
            d = a + golden_ratio * (b - a)

    refraction_x = (a + b) / 2

    return (
        refraction_x,
        interface_depth
    )

def two_layer_refraction_ray(
    source,
    receiver,
    interface_depth,
    velocity1,
    velocity2,
    xmin,
    xmax
):
    """
    Constrói o raio refratado que atravessa uma
    interface horizontal entre dois meios isotrópicos.

    O ponto de transmissão é determinado pela
    minimização numérica do tempo de trânsito.
    """

    refraction_point = find_refraction_point_golden(
        source=source,
        receiver=receiver,
        interface_depth=interface_depth,
        velocity1=velocity1,
        velocity2=velocity2,
        xmin=xmin,
        xmax=xmax
    )

    points = [
        (source.x, source.z),
        refraction_point,
        (receiver.x, receiver.z),
    ]

    return Ray(points)

def two_layer_refraction_parameters(
    earth_model,
    x
):
    """
    Obtém os parâmetros necessários para o ray tracing
    refratado em um EarthModel com duas camadas
    horizontais.

    Parameters
    ----------
    earth_model : EarthModel
        Modelo geológico contendo pelo menos duas camadas.

    x : float
        Coordenada horizontal onde a profundidade da
        interface será avaliada.

    Returns
    -------
    tuple
        interface_depth, velocity1, velocity2, xmin, xmax
    """

    if len(earth_model.layers) < 2:
        raise ValueError(
            "O EarthModel deve possuir pelo menos duas camadas."
        )

    layer1 = earth_model.layers[0]
    layer2 = earth_model.layers[1]

    interface = layer1.bottom

    interface_depth = interface.z(x)

    velocity1 = layer1.material.vp
    velocity2 = layer2.material.vp

    xmin = interface.xmin
    xmax = interface.xmax

    return (
        interface_depth,
        velocity1,
        velocity2,
        xmin,
        xmax,
    )

def two_layer_refraction_ray_from_earth_model(
    earth_model,
    source,
    receiver
):
    """
    Constrói o raio refratado em um EarthModel
    formado por duas camadas horizontais.

    Os parâmetros geométricos e as velocidades
    são obtidos diretamente do EarthModel.
    """

    midpoint_x = (
        source.x + receiver.x
    ) / 2

    (
        interface_depth,
        velocity1,
        velocity2,
        xmin,
        xmax,
    ) = two_layer_refraction_parameters(
        earth_model=earth_model,
        x=midpoint_x
    )

    return two_layer_refraction_ray(
        source=source,
        receiver=receiver,
        interface_depth=interface_depth,
        velocity1=velocity1,
        velocity2=velocity2,
        xmin=xmin,
        xmax=xmax
    )

def two_layer_refraction_travel_time_from_earth_model(
    earth_model,
    source,
    receiver
):
    """
    Calcula o tempo de trânsito do raio refratado
    através de duas camadas horizontais.

    O caminho do raio e as velocidades são obtidos
    a partir do EarthModel.
    """

    ray = two_layer_refraction_ray_from_earth_model(
        earth_model=earth_model,
        source=source,
        receiver=receiver
    )

    return two_layer_ray_travel_time(
        ray=ray,
        earth_model=earth_model
    )