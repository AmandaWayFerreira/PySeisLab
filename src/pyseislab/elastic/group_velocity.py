import math

from pyseislab.elastic.christoffel import (
    phase_velocities_xz,
)


def qp_group_velocity_xz(
    material,
    theta,
    h=1e-6,
):
    """
    Calcula as componentes da velocidade de grupo qP
    no plano x-z.

    Parameters
    ----------
    material : VTIMaterial
        Material VTI.

    theta : float
        Ângulo de fase em radianos,
        medido a partir da vertical.

    h : float
        Incremento angular usado na derivada
        numérica, em radianos.

    Returns
    -------
    tuple
        (vgx, vgz), em m/s.
    """

    v_qp, _ = phase_velocities_xz(
        material=material,
        theta=theta,
    )

    v_plus, _ = phase_velocities_xz(
        material=material,
        theta=theta + h,
    )

    v_minus, _ = phase_velocities_xz(
        material=material,
        theta=theta - h,
    )

    dv_dtheta = (
        v_plus - v_minus
    ) / (2.0 * h)

    vgx = (
        v_qp * math.sin(theta)
        + dv_dtheta * math.cos(theta)
    )

    vgz = (
        v_qp * math.cos(theta)
        - dv_dtheta * math.sin(theta)
    )

    return (
        vgx,
        vgz,
    )

def qp_group_angle(
    material,
    theta,
    h=1e-6,
):
    """
    Calcula o ângulo da velocidade de grupo qP.

    Parameters
    ----------
    material : VTIMaterial
        Material VTI.

    theta : float
        Ângulo de fase em radianos,
        medido a partir da vertical.

    h : float
        Incremento usado na derivada numérica.

    Returns
    -------
    float
        Ângulo de grupo em radianos,
        medido a partir da vertical.
    """

    vgx, vgz = qp_group_velocity_xz(
        material=material,
        theta=theta,
        h=h,
    )

    return math.atan2(
        vgx,
        vgz,
    )