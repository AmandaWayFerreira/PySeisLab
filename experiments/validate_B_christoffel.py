
import numpy as np

from pyseislab.elastic.vti_material import VTIMaterial

from pyseislab.elastic.christoffel import (
    phase_velocities_xz,
)


# ==========================================
# 1. Propriedades fixas
# ==========================================

vp0 = 2500.0
vs0 = 1250.0
rho = 2300.0

r = (vs0 / vp0)**2


# ==========================================
# 2. Modelos anisotropicos
# ==========================================

models = {
    "M1": (0.00, 0.00),
    "M2": (0.05, 0.02),
    "M3": (0.10, 0.05),
    "M4": (0.15, 0.08),
    "M5": (0.20, 0.10),
}


# ==========================================
# 3. Pequenos angulos de fase
# ==========================================

angles = np.linspace(
    0.01,
    0.05,
    100,
)


# ==========================================
# 4. Validacao dos coeficientes
# ==========================================

for name, (epsilon, delta) in models.items():

    material = VTIMaterial(
        vp0=vp0,
        vs0=vs0,
        rho=rho,
        epsilon=epsilon,
        delta=delta,
    )

    # Coeficiente analitico
    B_analytical = (
        epsilon
        - (4.0 / 3.0) * delta
        - 0.5 * delta**2
        + (
            2.0 * delta * (epsilon - delta)
            / (1.0 - r)
        )
    )

    # Velocidades de fase pela matriz
    # de Christoffel
    phase_velocities = []

    for theta in angles:

        v_qp, _ = phase_velocities_xz(
            material=material,
            theta=float(theta),
        )

        phase_velocities.append(v_qp)

    phase_velocities = np.asarray(
        phase_velocities
    )

    # Funcao que tende a B
    # quando theta tende a zero
    y = (
        phase_velocities / vp0
        - 1.0
        - delta * angles**2
    ) / angles**4

    # Extrapolacao polinomial
    # y = B + C*theta^2 + D*theta^4
    coefficients = np.polynomial.polynomial.polyfit(
        angles**2,
        y,
        deg=2,
    )

    B_numerical = coefficients[0]

    absolute_error = abs(
        B_numerical - B_analytical
    )

    print(f"\nModelo {name}")
    print("-" * 45)

    print(f"Epsilon = {epsilon:.4f}")
    print(f"Delta   = {delta:.4f}")

    print(f"B analitico = {B_analytical:.10e}")
    print(f"B numerico  = {B_numerical:.10e}")

    print(
        f"Erro absoluto = "
        f"{absolute_error:.10e}"
    )

    if abs(B_analytical) > 1e-12:

        relative_error = (
            absolute_error
            / abs(B_analytical)
            * 100.0
        )

        print(
            f"Erro relativo = "
            f"{relative_error:.8f} %"
        )

    else:

        print("Erro relativo: nao definido")

    if absolute_error < 1e-6:

        print("Status: APROVADO")

    else:

        print("Status: REVISAR")


print("\nValidacao numerica finalizada.")
