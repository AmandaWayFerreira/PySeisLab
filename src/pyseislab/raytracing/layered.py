import math

from pyseislab.raytracing.ray import Ray

def horizontal_offset_from_ray_parameter(
    thicknesses,
    velocities,
    ray_parameter
):
    """
    Calcula o deslocamento horizontal total de um raio
    transmitido através de camadas horizontais isotrópicas
    para um determinado parâmetro de raio.

    Parameters
    ----------
    thicknesses : sequence of float
        Espessura vertical percorrida em cada camada.

    velocities : sequence of float
        Velocidade P correspondente a cada camada.

    ray_parameter : float
        Parâmetro de raio p, em s/m.

    Returns
    -------
    float
        Deslocamento horizontal total.
    """

    if len(thicknesses) != len(velocities):
        raise ValueError(
            "Deve existir uma velocidade para cada espessura."
        )

    if any(
        thickness <= 0
        for thickness in thicknesses
    ):
        raise ValueError(
            "Todas as espessuras devem ser maiores que zero."
        )

    if any(
        velocity <= 0
        for velocity in velocities
    ):
        raise ValueError(
            "Todas as velocidades devem ser maiores que zero."
        )

    if ray_parameter < 0:
        raise ValueError(
            "O parâmetro de raio deve ser não negativo."
        )

    total_offset = 0.0

    for thickness, velocity in zip(
        thicknesses,
        velocities
    ):
        pv = ray_parameter * velocity

        if pv >= 1:
            raise ValueError(
                "O parâmetro de raio está fora do intervalo físico."
            )

        horizontal_offset = (
            thickness
            * pv
            / math.sqrt(1 - pv ** 2)
        )

        total_offset += horizontal_offset

    return total_offset

def find_ray_parameter_bisection(
    thicknesses,
    velocities,
    target_offset,
    tolerance=1e-8,
    max_iterations=200
):
    """
    Encontra o parâmetro de raio p que produz um
    determinado deslocamento horizontal em um modelo
    de camadas horizontais isotrópicas.

    A raiz de

        X(p) - target_offset = 0

    é encontrada pelo método da bisseção.
    """

    if target_offset < 0:
        raise ValueError(
            "O deslocamento alvo deve ser não negativo."
        )

    if tolerance <= 0:
        raise ValueError(
            "A tolerância deve ser maior que zero."
        )

    if max_iterations <= 0:
        raise ValueError(
            "max_iterations deve ser maior que zero."
        )

    if target_offset == 0:
        return 0.0

    max_velocity = max(velocities)

    p_low = 0.0

    # Mantemos o limite ligeiramente abaixo
    # do valor crítico 1 / Vmax.
    p_high = (
        1.0 / max_velocity
    ) * (1.0 - 1e-12)

    for _ in range(max_iterations):
        p_mid = (
            p_low + p_high
        ) / 2.0

        offset_mid = (
            horizontal_offset_from_ray_parameter(
                thicknesses=thicknesses,
                velocities=velocities,
                ray_parameter=p_mid
            )
        )

        residual = (
            offset_mid - target_offset
        )

        if abs(residual) < tolerance:
            return p_mid

        if residual < 0:
            p_low = p_mid
        else:
            p_high = p_mid

    return (
        p_low + p_high
    ) / 2.0

def ray_angles_from_parameter(
    velocities,
    ray_parameter
):
    """
    Calcula o ângulo do raio em cada camada a partir
    do parâmetro de raio p.

    Os ângulos são medidos em relação à normal
    vertical e retornados em radianos.

    Parameters
    ----------
    velocities : sequence of float
        Velocidades P das camadas.

    ray_parameter : float
        Parâmetro de raio p, em s/m.

    Returns
    -------
    list of float
        Ângulos do raio em cada camada, em radianos.
    """

    if any(
        velocity <= 0
        for velocity in velocities
    ):
        raise ValueError(
            "Todas as velocidades devem ser maiores que zero."
        )

    if ray_parameter < 0:
        raise ValueError(
            "O parâmetro de raio deve ser não negativo."
        )

    angles = []

    for velocity in velocities:
        pv = ray_parameter * velocity

        if pv > 1:
            raise ValueError(
                "O parâmetro de raio está fora do intervalo físico."
            )

        angle = math.asin(pv)

        angles.append(angle)

    return angles

def horizontal_offsets_from_ray_parameter(
    thicknesses,
    velocities,
    ray_parameter
):
    """
    Calcula o deslocamento horizontal do raio
    em cada camada.

    Returns
    -------
    list of float
        Deslocamento horizontal correspondente
        a cada camada.
    """

    if len(thicknesses) != len(velocities):
        raise ValueError(
            "Deve existir uma velocidade para cada espessura."
        )

    if any(
        thickness <= 0
        for thickness in thicknesses
    ):
        raise ValueError(
            "Todas as espessuras devem ser maiores que zero."
        )

    if any(
        velocity <= 0
        for velocity in velocities
    ):
        raise ValueError(
            "Todas as velocidades devem ser maiores que zero."
        )

    if ray_parameter < 0:
        raise ValueError(
            "O parâmetro de raio deve ser não negativo."
        )

    offsets = []

    for thickness, velocity in zip(
        thicknesses,
        velocities
    ):
        pv = ray_parameter * velocity

        if pv >= 1:
            raise ValueError(
                "O parâmetro de raio está fora do intervalo físico."
            )

        offset = (
            thickness
            * pv
            / math.sqrt(1 - pv ** 2)
        )

        offsets.append(offset)

    return offsets

def layered_ray_points(
    source,
    thicknesses,
    velocities,
    ray_parameter
):
    """
    Constrói os pontos de um raio transmitido através
    de camadas horizontais isotrópicas.

    Parameters
    ----------
    source : Source
        Fonte sísmica.

    thicknesses : sequence of float
        Espessura vertical percorrida em cada camada.

    velocities : sequence of float
        Velocidade P de cada camada.

    ray_parameter : float
        Parâmetro de raio p, em s/m.

    Returns
    -------
    list of tuple
        Pontos (x, z) do caminho do raio.
    """

    offsets = horizontal_offsets_from_ray_parameter(
        thicknesses=thicknesses,
        velocities=velocities,
        ray_parameter=ray_parameter
    )

    points = [
        (source.x, source.z)
    ]

    current_x = source.x
    current_z = source.z

    for thickness, offset in zip(
        thicknesses,
        offsets
    ):
        current_x += offset
        current_z += thickness

        points.append(
            (current_x, current_z)
        )

    return points

def layered_ray_from_parameter(
    source,
    thicknesses,
    velocities,
    ray_parameter
):
    """
    Constrói um Ray para um meio formado por
    camadas horizontais isotrópicas, dado o
    parâmetro de raio p.
    """

    points = layered_ray_points(
        source=source,
        thicknesses=thicknesses,
        velocities=velocities,
        ray_parameter=ray_parameter
    )

    return Ray(points)

def layered_ray_travel_time(
    ray,
    velocities
):
    """
    Calcula o tempo total de trânsito de um raio
    através de N camadas horizontais isotrópicas.

    Parameters
    ----------
    ray : Ray
        Raio contendo um segmento para cada camada.

    velocities : sequence of float
        Velocidade P correspondente a cada segmento.

    Returns
    -------
    float
        Tempo total de trânsito.
    """

    if len(ray.segment_lengths) != len(velocities):
        raise ValueError(
            "Deve existir uma velocidade para cada segmento do raio."
        )

    if any(
        velocity <= 0
        for velocity in velocities
    ):
        raise ValueError(
            "Todas as velocidades devem ser maiores que zero."
        )

    travel_time = 0.0

    for length, velocity in zip(
        ray.segment_lengths,
        velocities
    ):
        travel_time += (
            length / velocity
        )

    return travel_time

def layered_ray_from_offset(
    source,
    thicknesses,
    velocities,
    target_offset
):
    """
    Constrói o raio transmitido através de N camadas
    horizontais isotrópicas para um deslocamento
    horizontal fonte-receptor conhecido.

    O parâmetro de raio é determinado numericamente
    pelo método da bisseção.
    """

    ray_parameter = find_ray_parameter_bisection(
        thicknesses=thicknesses,
        velocities=velocities,
        target_offset=target_offset
    )

    return layered_ray_from_parameter(
        source=source,
        thicknesses=thicknesses,
        velocities=velocities,
        ray_parameter=ray_parameter
    )

def layered_parameters_from_earth_model(
    earth_model,
    x
):
    """
    Extrai espessuras e velocidades P de um EarthModel
    formado por camadas horizontais.

    Parameters
    ----------
    earth_model : EarthModel
        Modelo geológico estratificado.

    x : float
        Coordenada horizontal usada para avaliar
        topo e base das camadas.

    Returns
    -------
    tuple
        (thicknesses, velocities)
    """

    if len(earth_model.layers) == 0:
        raise ValueError(
            "O EarthModel deve possuir pelo menos uma camada."
        )

    thicknesses = []
    velocities = []

    for layer in earth_model.layers:
        top_depth = layer.top.z(x)
        bottom_depth = layer.bottom.z(x)

        thickness = (
            bottom_depth - top_depth
        )

        if thickness <= 0:
            raise ValueError(
                "A espessura das camadas deve ser maior que zero."
            )

        thicknesses.append(
            thickness
        )

        velocities.append(
            layer.material.vp
        )

    return (
        thicknesses,
        velocities,
    )

def layered_ray_from_earth_model(
    earth_model,
    source,
    receiver
):
    """
    Constrói um raio transmitido através de um
    EarthModel formado por camadas horizontais
    isotrópicas.

    As espessuras e velocidades são obtidas
    diretamente do EarthModel.
    """

    target_offset = (
        receiver.x - source.x
    )

    if target_offset < 0:
        raise ValueError(
            "O receptor deve estar à direita da fonte."
        )

    midpoint_x = (
        source.x + receiver.x
    ) / 2.0

    thicknesses, velocities = (
        layered_parameters_from_earth_model(
            earth_model=earth_model,
            x=midpoint_x
        )
    )

    ray = layered_ray_from_offset(
        source=source,
        thicknesses=thicknesses,
        velocities=velocities,
        target_offset=target_offset
    )

    return ray

def layered_travel_time_from_earth_model(
    earth_model,
    source,
    receiver
):
    """
    Calcula o tempo de trânsito de um raio transmitido
    através de um EarthModel formado por camadas
    horizontais isotrópicas.
    """

    ray = layered_ray_from_earth_model(
        earth_model=earth_model,
        source=source,
        receiver=receiver
    )

    midpoint_x = (
        source.x + receiver.x
    ) / 2.0

    _, velocities = (
        layered_parameters_from_earth_model(
            earth_model=earth_model,
            x=midpoint_x
        )
    )

    return layered_ray_travel_time(
        ray=ray,
        velocities=velocities
    )

def layered_reflection_travel_time(
    thicknesses,
    velocities,
    offset
):
    """
    Calcula o tempo total de reflexão em camadas
    horizontais isotrópicas para uma geometria
    fonte-receptor simétrica.

    Parameters
    ----------
    thicknesses : sequence of float
        Espessuras das camadas acima do refletor.

    velocities : sequence of float
        Velocidades P das camadas.

    offset : float
        Afastamento total entre fonte e receptor.

    Returns
    -------
    float
        Tempo total de reflexão.
    """

    if offset < 0:
        raise ValueError(
            "O afastamento deve ser não negativo."
        )

    half_offset = offset / 2.0

    ray_parameter = find_ray_parameter_bisection(
        thicknesses=thicknesses,
        velocities=velocities,
        target_offset=half_offset
    )

    one_way_time = 0.0

    for thickness, velocity in zip(
        thicknesses,
        velocities
    ):
        pv = ray_parameter * velocity

        one_way_time += (
            thickness
            / (
                velocity
                * math.sqrt(1 - pv ** 2)
            )
        )

    return 2.0 * one_way_time

def rms_velocity(
    thicknesses,
    velocities
):
    """
    Calcula a velocidade RMS até um refletor em um
    modelo de camadas horizontais isotrópicas.

    Parameters
    ----------
    thicknesses : sequence of float
        Espessuras das camadas acima do refletor.

    velocities : sequence of float
        Velocidades P das camadas.

    Returns
    -------
    float
        Velocidade RMS.
    """

    if len(thicknesses) != len(velocities):
        raise ValueError(
            "Deve existir uma velocidade para cada espessura."
        )

    if len(thicknesses) == 0:
        raise ValueError(
            "Deve existir pelo menos uma camada."
        )

    if any(
        thickness <= 0
        for thickness in thicknesses
    ):
        raise ValueError(
            "Todas as espessuras devem ser maiores que zero."
        )

    if any(
        velocity <= 0
        for velocity in velocities
    ):
        raise ValueError(
            "Todas as velocidades devem ser maiores que zero."
        )

    weighted_velocity_squared = 0.0
    total_vertical_time = 0.0

    for thickness, velocity in zip(
        thicknesses,
        velocities
    ):
        interval_time = (
            thickness / velocity
        )

        weighted_velocity_squared += (
            velocity ** 2
            * interval_time
        )

        total_vertical_time += interval_time

    return math.sqrt(
        weighted_velocity_squared
        / total_vertical_time
    )

def nmo_reflection_time(
    thicknesses,
    velocities,
    offset
):
    """
    Calcula o tempo de reflexão pela aproximação
    hiperbólica de NMO usando a velocidade RMS.

    Parameters
    ----------
    thicknesses : sequence of float
        Espessuras das camadas acima do refletor.

    velocities : sequence of float
        Velocidades P das camadas.

    offset : float
        Afastamento total fonte-receptor.

    Returns
    -------
    float
        Tempo de reflexão aproximado por NMO.
    """

    if offset < 0:
        raise ValueError(
            "O afastamento deve ser não negativo."
        )

    if len(thicknesses) != len(velocities):
        raise ValueError(
            "Deve existir uma velocidade para cada espessura."
        )

    if len(thicknesses) == 0:
        raise ValueError(
            "Deve existir pelo menos uma camada."
        )

    zero_offset_time = 0.0

    for thickness, velocity in zip(
        thicknesses,
        velocities
    ):
        zero_offset_time += (
            thickness / velocity
        )

    zero_offset_time *= 2.0

    vrms = rms_velocity(
        thicknesses=thicknesses,
        velocities=velocities
    )

    return math.sqrt(
        zero_offset_time ** 2
        + offset ** 2 / vrms ** 2
    )

def layered_reflection_curve(
    thicknesses,
    velocities,
    offsets
):
    """
    Calcula a curva de tempos de reflexão para uma
    sequência de offsets em um modelo de camadas
    horizontais isotrópicas.

    Parameters
    ----------
    thicknesses : sequence of float
        Espessuras das camadas acima do refletor.

    velocities : sequence of float
        Velocidades P das camadas.

    offsets : sequence of float
        Afastamentos fonte-receptor.

    Returns
    -------
    list of float
        Tempo de reflexão correspondente a cada offset.
    """

    times = []

    for offset in offsets:
        travel_time = layered_reflection_travel_time(
            thicknesses=thicknesses,
            velocities=velocities,
            offset=offset
        )

        times.append(
            travel_time
        )

    return times

def layered_reflection_times_from_cmp_gather(
    cmp_gather,
    thicknesses,
    velocities
):
    """
    Calcula os tempos de reflexão para todos os pares
    fonte-receptor de um CMP gather em um modelo de
    camadas horizontais isotrópicas.

    Parameters
    ----------
    cmp_gather : CMPGather
        Conjunto de pares fonte-receptor associados
        ao mesmo common midpoint.

    thicknesses : sequence of float
        Espessuras das camadas acima do refletor.

    velocities : sequence of float
        Velocidades P das camadas.

    Returns
    -------
    list of float
        Tempo de reflexão correspondente a cada par
        fonte-receptor do gather.
    """

    offsets = cmp_gather.offsets()

    return layered_reflection_curve(
        thicknesses=thicknesses,
        velocities=velocities,
        offsets=offsets
    )

def layered_reflection_times_from_earth_model_and_cmp(
    earth_model,
    cmp_gather
):
    """
    Calcula os tempos de reflexão de um CMP gather
    diretamente a partir de um EarthModel formado por
    camadas horizontais isotrópicas.

    Parameters
    ----------
    earth_model : EarthModel
        Modelo geológico contendo as camadas acima
        do refletor.

    cmp_gather : CMPGather
        Conjunto de pares fonte-receptor associados
        ao mesmo common midpoint.

    Returns
    -------
    list of float
        Tempo de reflexão correspondente a cada par
        fonte-receptor do CMP gather.
    """

    thicknesses, velocities = (
        layered_parameters_from_earth_model(
            earth_model=earth_model,
            x=cmp_gather.midpoint
        )
    )

    return layered_reflection_times_from_cmp_gather(
        cmp_gather=cmp_gather,
        thicknesses=thicknesses,
        velocities=velocities
    )

def internal_reflection_times_from_earth_model(
    earth_model,
    offset,
    x
):
    """
    Calcula os tempos de reflexão primária das interfaces
    internas de um EarthModel horizontal e isotrópico.

    Parameters
    ----------
    earth_model : EarthModel
        Modelo geológico.

    offset : float
        Offset fonte-receptor, em metros.

    x : float
        Coordenada horizontal usada para obter as
        espessuras das camadas.

    Returns
    -------
    list of float
        Tempos de reflexão das interfaces internas,
        da mais rasa para a mais profunda.
    """

    thicknesses, velocities = (
        layered_parameters_from_earth_model(
            earth_model=earth_model,
            x=x
        )
    )

    times = []

    for reflector_index in range(
        1,
        len(thicknesses)
    ):
        reflector_thicknesses = (
            thicknesses[:reflector_index]
        )

        reflector_velocities = (
            velocities[:reflector_index]
        )

        reflection_time = (
            layered_reflection_travel_time(
                thicknesses=reflector_thicknesses,
                velocities=reflector_velocities,
                offset=offset
            )
        )

        times.append(
            reflection_time
        )

    return times