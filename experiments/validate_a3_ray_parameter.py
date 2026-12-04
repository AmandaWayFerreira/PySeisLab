
import numpy as np

from pyseislab.elastic.vti_material import VTIMaterial

from pyseislab.raytracing.vti_layered import (
    mixed_reflection_offset,
)


# ==========================================
# 1. Propriedades fixas
# ==========================================

h1 = 500.0
v1 = 2000.0

h2 = 500.0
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
# 3. Parametros horizontais do raio
# ==========================================

p_values = np.linspace(
    1e-5,
    5e-5,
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

    # Coeficiente angular B
    B = (
        epsilon
        - (4.0 / 3.0) * delta
        - 0.5 * delta**2
        + (
            2.0 * delta * (epsilon - delta)
            / (1.0 - r)
        )
    )

    # Coeficiente cubico C3
    C3 = (
        4.0 * B
        + 4.0 * delta**2
        + (10.0 / 3.0) * delta
        + 0.5
    )

    # Coeficiente linear
    a1 = 2.0 * (
        h1 * v1
        + h2 * vp0 * (1.0 + 2.0 * delta)
    )

    # Coeficiente cubico analitico
    a3_analytical = (
        h1 * v1**3
        + 2.0 * h2 * vp0**3 * C3
    )

    # Offsets calculados pelo solver
    calculated_offsets = np.array([
        mixed_reflection_offset(
            p=float(p),
            iso_thickness=h1,
            iso_velocity=v1,
            vti_thickness=h2,
            vti_material=material,
        )
        for p in p_values
    ])

    # Funcao que tende a a3
    # quando p tende a zero
    y = (
        calculated_offsets - a1 * p_values
    ) / p_values**3

    # Variavel adimensional para melhorar
    # o condicionamento numerico do ajuste
    q = vp0 * p_values

    # Extrapolacao polinomial
    coefficients = np.polynomial.polynomial.polyfit(
        q**2,
        y,
        deg=2,
    )

    a3_numerical = coefficients[0]

    absolute_error = abs(
        a3_numerical - a3_analytical
    )

    relative_error = (
        absolute_error
        / abs(a3_analytical)
        * 100.0
    )

    print(f"\nModelo {name}")
    print("-" * 45)

    print(f"Epsilon = {epsilon:.4f}")
    print(f"Delta   = {delta:.4f}")

    print(f"a1 = {a1:.10e}")

    print(
        f"a3 analitico = "
        f"{a3_analytical:.10e}"
    )

    print(
        f"a3 numerico  = "
        f"{a3_numerical:.10e}"
    )

    print(
        f"Erro absoluto = "
        f"{absolute_error:.10e}"
    )

    print(
        f"Erro relativo = "
        f"{relative_error:.8f} %"
    )

    if relative_error < 0.01:

        print("Status: APROVADO")

    else:

        print("Status: REVISAR")


print("\nValidacao numerica finalizada.")
