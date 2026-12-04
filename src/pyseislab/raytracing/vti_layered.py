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
    tolerance=1e-14,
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

def mixed_reflection_offset(
    p,
    iso_thickness,
    iso_velocity,
    vti_thickness,
    vti_material,
):
    """
    Calcula o offset total de uma reflexão
    em um modelo com uma camada isotrópica
    sobre uma camada VTI.

    O refletor é horizontal e está localizado
    na base da camada VTI.

    Returns
    -------
    float
        Offset total da reflexão, em metros.
    """

    dx_iso, _ = isotropic_layer_contribution(
        thickness=iso_thickness,
        velocity=iso_velocity,
        p=p,
    )

    dx_vti, _ = vti_layer_contribution(
        thickness=vti_thickness,
        material=vti_material,
        p=p,
    )

    return 2.0 * (dx_iso + dx_vti)

def mixed_reflection_time(
    p,
    iso_thickness,
    iso_velocity,
    vti_thickness,
    vti_material,
):
    """
    Calcula o tempo total de reflexão qP
    em um modelo com uma camada isotrópica
    sobre uma camada VTI.

    O refletor é horizontal e está localizado
    na base da camada VTI.

    Returns
    -------
    float
        Tempo total de reflexão, em segundos.
    """

    _, dt_iso = isotropic_layer_contribution(
        thickness=iso_thickness,
        velocity=iso_velocity,
        p=p,
    )

    _, dt_vti = vti_layer_contribution(
        thickness=vti_thickness,
        material=vti_material,
        p=p,
    )

    return 2.0 * (dt_iso + dt_vti)

def ray_parameter_from_offset(
    offset,
    iso_thickness,
    iso_velocity,
    vti_thickness,
    vti_material,
    tolerance=1e-6,
    max_iterations=100,
):
    """
    Determina o parametro horizontal do raio
    para um offset conhecido, usando bissecao.

    Modelo: camada isotropica sobre camada VTI,
    com refletor horizontal na base da VTI.
    """

    if offset < 0.0:
        raise ValueError(
            "offset deve ser nao negativo."
        )

    if offset == 0.0:
        return 0.0

    vti_horizontal_velocity = (
        vti_material.vp0
        * math.sqrt(
            1.0 + 2.0 * vti_material.epsilon
        )
    )

    p_high = 0.999 * min(
        1.0 / iso_velocity,
        1.0 / vti_horizontal_velocity,
    )

    p_low = 0.0

    def residual(p):
        calculated_offset = mixed_reflection_offset(
            p=p,
            iso_thickness=iso_thickness,
            iso_velocity=iso_velocity,
            vti_thickness=vti_thickness,
            vti_material=vti_material,
        )

        return calculated_offset - offset

    f_low = residual(p_low)
    f_high = residual(p_high)

    if f_low * f_high > 0.0:
        raise ValueError(
            "Nao foi possivel encontrar um intervalo "
            "valido para o parametro do raio."
        )

    for _ in range(max_iterations):

        p_mid = 0.5 * (p_low + p_high)

        f_mid = residual(p_mid)

        if abs(f_mid) < tolerance:
            return p_mid

        if f_low * f_mid <= 0.0:
            p_high = p_mid
        else:
            p_low = p_mid
            f_low = f_mid

    raise RuntimeError(
        "A bissecao nao convergiu."
    )


def mixed_reflection_traveltime(
    offset,
    iso_thickness,
    iso_velocity,
    vti_thickness,
    vti_material,
):
    """
    Calcula o tempo de reflexao qP
    para um offset conhecido.

    Modelo com uma camada isotropica
    sobre uma camada VTI horizontal.

    Returns
    -------
    float
        Tempo total de reflexao, em segundos.
    """

    p = ray_parameter_from_offset(
        offset=offset,
        iso_thickness=iso_thickness,
        iso_velocity=iso_velocity,
        vti_thickness=vti_thickness,
        vti_material=vti_material,
    )

    time = mixed_reflection_time(
        p=p,
        iso_thickness=iso_thickness,
        iso_velocity=iso_velocity,
        vti_thickness=vti_thickness,
        vti_material=vti_material,
    )

    return time

def mixed_reflection_traveltime_curve(
    offsets,
    iso_thickness,
    iso_velocity,
    vti_thickness,
    vti_material,
):
    """
    Calcula a curva de tempo de reflexao qP
    para um conjunto de offsets.

    Modelo com camada isotropica sobre VTI
    e refletor horizontal na base da VTI.

    Returns
    -------
    list
        Tempos de reflexao em segundos.
    """

    times = []

    for offset in offsets:

        time = mixed_reflection_traveltime(
            offset=offset,
            iso_thickness=iso_thickness,
            iso_velocity=iso_velocity,
            vti_thickness=vti_thickness,
            vti_material=vti_material,
        )

        times.append(time)

    return times

def three_layer_reflection_traveltimes(
    offsets,
    iso_thickness,
    iso_velocity,
    vti_thickness,
    vti_material,
):
    """
    Calcula os tempos das duas reflexoes primarias
    em um modelo horizontal de tres camadas:

    1. Isotropica
    2. VTI
    3. Semiespaco isotropico

    A velocidade da terceira camada nao entra no
    calculo cinemático desses dois eventos.
    """

    # Primeira interface: isotropico / VTI
    t01 = 2.0 * iso_thickness / iso_velocity

    first_reflection = [
        (
            t01**2
            + (float(offset) / iso_velocity)**2
        ) ** 0.5
        for offset in offsets
    ]

    # Segunda interface: VTI / isotropico
    second_reflection = (
        mixed_reflection_traveltime_curve(
            offsets=offsets,
            iso_thickness=iso_thickness,
            iso_velocity=iso_velocity,
            vti_thickness=vti_thickness,
            vti_material=vti_material,
        )
    )

    return first_reflection, second_reflection