def ray_travel_time_from_velocities(
    ray,
    velocities
):
    """
    Calcula o tempo total de trânsito de um raio
    quando a velocidade de cada segmento é conhecida.

    Parameters
    ----------
    ray : Ray
        Caminho geométrico do raio.

    velocities : sequence of float
        Velocidade correspondente a cada segmento
        do raio.

    Returns
    -------
    float
        Tempo total de trânsito.
    """

    segment_lengths = ray.segment_lengths

    if len(segment_lengths) != len(velocities):
        raise ValueError(
            "Deve existir uma velocidade para cada segmento."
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
        segment_lengths,
        velocities
    ):
        travel_time += (
            length / velocity
        )

    return travel_time

def two_layer_ray_travel_time(
    ray,
    earth_model
):
    """
    Calcula o tempo de trânsito de um raio que possui
    dois segmentos atravessando duas camadas do
    EarthModel.

    O primeiro segmento utiliza o Vp da primeira camada
    e o segundo segmento utiliza o Vp da segunda camada.
    """

    if len(ray.segments) != 2:
        raise ValueError(
            "O raio deve possuir exatamente dois segmentos."
        )

    if len(earth_model.layers) < 2:
        raise ValueError(
            "O EarthModel deve possuir pelo menos duas camadas."
        )

    velocity1 = earth_model.layers[0].material.vp
    velocity2 = earth_model.layers[1].material.vp

    return ray_travel_time_from_velocities(
        ray=ray,
        velocities=[
            velocity1,
            velocity2,
        ]
    )