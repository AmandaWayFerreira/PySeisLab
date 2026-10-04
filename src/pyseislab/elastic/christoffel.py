import math


def christoffel_matrix_xz(
    material,
    theta,
):
    """
    Matriz de Christoffel 2x2 para propagação
    no plano x-z de um meio VTI.

    Parameters
    ----------
    material : VTIMaterial
        Material VTI.

    theta : float
        Ângulo de fase em radianos, medido
        a partir do eixo vertical.

    Returns
    -------
    tuple
        Matriz 2x2 representada como:
        ((g11, g13), (g13, g33))
    """

    nx = math.sin(theta)
    nz = math.cos(theta)

    g11 = (
        material.c11 * nx ** 2
        + material.c55 * nz ** 2
    )

    g33 = (
        material.c55 * nx ** 2
        + material.c33 * nz ** 2
    )

    g13 = (
        (material.c13 + material.c55)
        * nx
        * nz
    )

    return (
        (g11, g13),
        (g13, g33),
    )

def phase_velocities_xz(
    material,
    theta,
):
    """
    Calcula as velocidades de fase qP e qSV
    para propagação no plano x-z de um meio VTI.

    Parameters
    ----------
    material : VTIMaterial
        Material VTI.

    theta : float
        Ângulo de fase em radianos, medido
        a partir do eixo vertical.

    Returns
    -------
    tuple
        (v_qp, v_qsv), em m/s.
    """

    matrix = christoffel_matrix_xz(
        material=material,
        theta=theta,
    )

    a = matrix[0][0]
    b = matrix[0][1]
    d = matrix[1][1]

    # Autovalores de uma matriz simétrica 2x2:
    #
    # | a  b |
    # | b  d |

    discriminant = (
        (a - d) ** 2
        + 4.0 * b ** 2
    ) ** 0.5

    lambda_plus = (
        a + d + discriminant
    ) / 2.0

    lambda_minus = (
        a + d - discriminant
    ) / 2.0

    v_qp = (
        lambda_plus
        / material.rho
    ) ** 0.5

    v_qsv = (
        lambda_minus
        / material.rho
    ) ** 0.5

    return (
        v_qp,
        v_qsv,
    )