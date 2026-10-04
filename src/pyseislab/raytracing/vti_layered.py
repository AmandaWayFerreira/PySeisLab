import math

from pyseislab.elastic.christoffel import (
    phase_velocities_xz,
)
from pyseislab.elastic.group_velocity import (
    qp_group_velocity_xz,
)


def phase_angle_from_ray_parameter(
    material,
    p,
    tolerance=1e-12,
    max_iterations=100,
):
    """
    Determina o ângulo de fase qP correspondente
    a um parâmetro horizontal do raio p.

    Resolve numericamente:

        sin(theta) / VqP(theta) = p

    Parameters
    ----------
    material : VTIMaterial
        Material VTI.

    p : float
        Componente horizontal da vagarosidade,
        em s/m.

    tolerance : float
        Tolerância da bisseção.

    max_iterations : int
        Número máximo de iterações.

    Returns
    -------
    float
        Ângulo de fase theta, em radianos,
        medido a partir da vertical.
    """

    if p < 0.0:
        raise ValueError(
            "p deve ser não negativo."
        )

    # Incidência vertical
    if p == 0.0:
        return 0.0

    def residual(theta):

        v_qp, _ = phase_velocities_xz(
            material=material,
            theta=theta,
        )

        return (
            math.sin(theta) / v_qp
            - p
        )

    theta_low = 0.0

    # Evita exatamente pi/2 no limite superior.
    theta_high = (
        math.pi / 2.0
        - 1e-10
    )

    f_low = residual(theta_low)
    f_high = residual(theta_high)

    if f_low * f_high > 0.0:
        raise ValueError(
            "Não foi possível encontrar um "
            "ângulo de fase para o valor de p."
        )

    for _ in range(max_iterations):

        theta_mid = (
            theta_low + theta_high
        ) / 2.0

        f_mid = residual(
            theta_mid
        )

        if abs(f_mid) < tolerance:
            return theta_mid

        if f_low * f_mid <= 0.0:
            theta_high = theta_mid
        else:
            theta_low = theta_mid
            f_low = f_mid

    return (
        theta_low + theta_high
    ) / 2.0

def vti_layer_contribution(
    thickness,
    material,
    p,
):
    """
    Calcula o deslocamento horizontal e o tempo
    de trânsito qP em uma camada VTI horizontal.

    Parameters
    ----------
    thickness : float
        Espessura vertical da camada, em metros.

    material : VTIMaterial
        Material VTI.

    p : float
        Componente horizontal da vagarosidade,
        em s/m.

    Returns
    -------
    tuple
        (dx, dt), onde:

        dx : float
            Deslocamento horizontal na camada, em m.

        dt : float
            Tempo de trânsito na camada, em s.
    """

    if thickness <= 0.0:
        raise ValueError(
            "thickness deve ser positivo."
        )

    theta = phase_angle_from_ray_parameter(
        material=material,
        p=p,
    )

    vgx, vgz = qp_group_velocity_xz(
        material=material,
        theta=theta,
    )

    if vgz <= 0.0:
        raise ValueError(
            "A componente vertical da velocidade "
            "de grupo deve ser positiva."
        )

    dx = (
        thickness
        * vgx
        / vgz
    )

    dt = (
        thickness
        / vgz
    )

    return (
        dx,
        dt,
    )

def isotropic_layer_contribution(
    thickness,
    velocity,
    p,
):
    """
    Calcula o deslocamento horizontal e o tempo
    de trânsito em uma camada isotrópica horizontal.

    A contribuição corresponde a uma única
    travessia da camada.

    Returns
    -------
    tuple
        (dx, dt)
    """

    if thickness <= 0.0:
        raise ValueError(
            "thickness deve ser positivo."
        )

    if velocity <= 0.0:
        raise ValueError(
            "velocity deve ser positiva."
        )

    pv = p * velocity

    if abs(pv) >= 1.0:
        raise ValueError(
            "O parâmetro do raio não permite "
            "propagação nessa camada."
        )

    vertical_factor = math.sqrt(
        1.0 - pv ** 2
    )

    dx = (
        thickness
        * pv
        / vertical_factor
    )

    dt = (
        thickness
        / (
            velocity
            * vertical_factor
        )
    )

    return (
        dx,
        dt,
    )