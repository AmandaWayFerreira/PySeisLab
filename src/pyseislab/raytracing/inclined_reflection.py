import math
from pyseislab.raytracing.ray import Ray


def inclined_reflection_path_length(
    source,
    receiver,
    geometry,
    x
):
    """
    Calcula o comprimento total do caminho
    fonte -> ponto na interface inclinada -> receptor.

    Parameters
    ----------
    source : Source
        Fonte sísmica.

    receiver : Receiver
        Receptor sísmico.

    geometry : InclinedGeometry
        Geometria da interface refletora.

    x : float
        Coordenada horizontal do ponto candidato
        à reflexão.

    Returns
    -------
    float
        Comprimento total do caminho.
    """

    z = geometry.z(x)

    source_distance = math.sqrt(
        (x - source.x) ** 2
        + (z - source.z) ** 2
    )

    receiver_distance = math.sqrt(
        (receiver.x - x) ** 2
        + (receiver.z - z) ** 2
    )

    return source_distance + receiver_distance

def find_inclined_reflection_point(
    source,
    receiver,
    geometry,
    xmin,
    xmax,
    tolerance=1e-8
):
    """
    Encontra numericamente o ponto de reflexão em uma
    interface inclinada usando busca da seção áurea.

    O método minimiza o comprimento total do caminho
    fonte -> interface -> receptor.
    """

    if xmin >= xmax:
        raise ValueError(
            "xmin deve ser menor que xmax."
        )

    if tolerance <= 0:
        raise ValueError(
            "A tolerância deve ser maior que zero."
        )

    def path_length(x):
        return inclined_reflection_path_length(
            source=source,
            receiver=receiver,
            geometry=geometry,
            x=x
        )

    golden_ratio = (math.sqrt(5) - 1) / 2

    a = xmin
    b = xmax

    c = b - golden_ratio * (b - a)
    d = a + golden_ratio * (b - a)

    while abs(b - a) > tolerance:
        if path_length(c) < path_length(d):
            b = d
            d = c
            c = b - golden_ratio * (b - a)
        else:
            a = c
            c = d
            d = a + golden_ratio * (b - a)

    reflection_x = (a + b) / 2
    reflection_z = geometry.z(reflection_x)

    return reflection_x, reflection_z


def inclined_interface_normal(geometry):
    """
    Retorna um vetor normal unitário à interface inclinada.
    """

    nx = -geometry.slope
    nz = 1.0

    norm = math.sqrt(
        nx ** 2 + nz ** 2
    )

    return (
        nx / norm,
        nz / norm
    )

def angle_with_normal(vector, normal):
    """
    Calcula o menor ângulo entre um vetor e a direção
    definida pela normal da interface.

    O resultado é retornado em radianos.
    """

    vx, vz = vector
    nx, nz = normal

    vector_norm = math.sqrt(
        vx ** 2 + vz ** 2
    )

    if vector_norm == 0:
        raise ValueError(
            "O vetor não pode possuir módulo zero."
        )

    dot_product = (
        vx * nx
        + vz * nz
    )

    cos_theta = abs(
        dot_product / vector_norm
    )

    # Proteção contra pequenos erros de ponto flutuante
    cos_theta = max(
        -1.0,
        min(1.0, cos_theta)
    )

    return math.acos(cos_theta)

def numerical_inclined_reflection_ray(
    pair,
    geometry,
    xmin,
    xmax
):
    """
    Constrói numericamente um raio refletido em uma
    interface inclinada.

    O ponto de reflexão é determinado pelo princípio
    de Fermat usando minimização numérica.
    """

    reflection_point = find_inclined_reflection_point(
        source=pair.source,
        receiver=pair.receiver,
        geometry=geometry,
        xmin=xmin,
        xmax=xmax
    )

    points = [
        (pair.source.x, pair.source.z),
        reflection_point,
        (pair.receiver.x, pair.receiver.z),
    ]

    return Ray(points)

def first_inclined_reflector_ray(
    earth_model,
    pair
):
    """
    Constrói numericamente o raio refletido na base
    inclinada da primeira camada de um EarthModel.
    """

    first_layer = earth_model.layers[0]
    reflector = first_layer.bottom

    geometry = reflector.geometry

    return numerical_inclined_reflection_ray(
        pair=pair,
        geometry=geometry,
        xmin=reflector.xmin,
        xmax=reflector.xmax
    )

def first_inclined_reflector_travel_time(
    earth_model,
    pair
):
    """
    Calcula o tempo de trânsito do raio refletido
    na base inclinada da primeira camada de um
    EarthModel homogêneo e isotrópico.
    """

    first_layer = earth_model.layers[0]

    ray = first_inclined_reflector_ray(
        earth_model=earth_model,
        pair=pair
    )

    vp = first_layer.material.vp

    return ray.travel_time(
        velocity=vp
    )

def reflect_point_across_inclined_interface(
    x,
    z,
    geometry
):
    """
    Reflete um ponto em relação à reta definida
    por uma InclinedGeometry.

    Returns
    -------
    tuple
        Coordenadas (x, z) do ponto imagem.
    """

    m = geometry.slope

    # A interface é escrita como:
    #
    # z = z0 + m * (x - x0)
    #
    # ou:
    #
    # m*x - z + (z0 - m*x0) = 0

    a = m
    b = -1.0
    c = geometry.z0 - m * geometry.x0

    denominator = (
        a ** 2 + b ** 2
    )

    distance_factor = (
        a * x
        + b * z
        + c
    ) / denominator

    reflected_x = (
        x - 2 * a * distance_factor
    )

    reflected_z = (
        z - 2 * b * distance_factor
    )

    return reflected_x, reflected_z

def inclined_reflection_travel_time_image(
    source,
    receiver,
    geometry,
    velocity
):
    """
    Calcula analiticamente o tempo de reflexão em uma
    interface plana inclinada usando o método da imagem.

    Esta solução é válida para um meio homogêneo
    e isotrópico.
    """

    if velocity <= 0:
        raise ValueError(
            "A velocidade deve ser maior que zero."
        )

    image_x, image_z = (
        reflect_point_across_inclined_interface(
            x=receiver.x,
            z=receiver.z,
            geometry=geometry
        )
    )

    image_distance = math.sqrt(
        (image_x - source.x) ** 2
        + (image_z - source.z) ** 2
    )

    return image_distance / velocity