
from pyseislab.raytracing.vti_layered import (
    vti_layer_contribution,
)


def homogeneous_vti_reflection_traveltime(
    offset,
    depth,
    material,
    tolerance=1e-6,
    max_iterations=100,
):
    """
    Calcula o tempo de reflexão qP em uma camada
    VTI homogênea sobre um refletor horizontal.

    Parameters
    ----------
    offset : float
        Distância fonte-receptor (m).
    depth : float
        Profundidade do refletor (m).
    material : VTIMaterial
        Propriedades elásticas e anisotrópicas.
    tolerance : float
        Tolerância para o erro de offset (m).
    max_iterations : int
        Número máximo de iterações.

    Returns
    -------
    float
        Tempo de reflexão (s).
    """

    if offset < 0:
        raise ValueError("offset deve ser não negativo.")

    if depth <= 0:
        raise ValueError("depth deve ser positivo.")

    if offset == 0:
        return 2.0 * depth / material.vp0

    # Limite horizontal do parâmetro do raio
    horizontal_velocity = (
        material.vp0 * (1.0 + 2.0 * material.epsilon) ** 0.5
    )

    p_low = 0.0
    p_high = 0.999 / horizontal_velocity

    for _ in range(max_iterations):

        p_mid = 0.5 * (p_low + p_high)

        dx, dt = vti_layer_contribution(
            thickness=depth,
            material=material,
            p=p_mid,
        )

        calculated_offset = 2.0 * dx

        if abs(calculated_offset - offset) < tolerance:
            return 2.0 * dt

        if calculated_offset < offset:
            p_low = p_mid
        else:
            p_high = p_mid

    raise RuntimeError(
        "O traçador não convergiu para o offset solicitado."
    )


def homogeneous_vti_reflection_curve(
    offsets,
    depth,
    material,
):
    """
    Calcula os tempos de reflexão para vários offsets.
    """

    return [
        homogeneous_vti_reflection_traveltime(
            offset=offset,
            depth=depth,
            material=material,
        )
        for offset in offsets
    ]
