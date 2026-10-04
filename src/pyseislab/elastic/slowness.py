import math

from pyseislab.elastic.christoffel import (
    phase_velocities_xz,
)


def qp_slowness_vector(
    material,
    theta,
):
    """
    Calcula o vetor de vagarosidade da onda qP
    no plano x-z de um meio VTI.

    Parameters
    ----------
    material : VTIMaterial
        Material VTI.

    theta : float
        Ângulo de fase em radianos,
        medido a partir da vertical.

    Returns
    -------
    tuple
        (sx, sz), componentes do vetor
        de vagarosidade em s/m.
    """

    v_qp, _ = phase_velocities_xz(
        material=material,
        theta=theta,
    )

    sx = (
        math.sin(theta)
        / v_qp
    )

    sz = (
        math.cos(theta)
        / v_qp
    )

    return (
        sx,
        sz,
    )