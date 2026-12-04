
import numpy as np


# ==========================================
# 1. Propriedades fixas
# ==========================================

h1 = 500.0
v1 = 2000.0

h2 = 500.0
vp0 = 2500.0
vs0 = 1250.0

t01 = 2.0 * h1 / v1
t02 = 2.0 * h2 / vp0

t0 = t01 + t02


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
# 3. Coeficientes analiticos
# ==========================================

for name, (epsilon, delta) in models.items():

    # Razao entre velocidades ao quadrado
    r = (vs0 / vp0)**2

    # Coeficiente angular da velocidade qP
    B = (
    epsilon
    - (4.0 / 3.0) * delta
    - 0.5 * delta**2
    + (
        2.0 * delta * (epsilon - delta)
        / (1.0 - r)
    )
)

    # Coeficiente cubico
    C3 = (
        4.0 * B
        + 4.0 * delta**2
        + (10.0 / 3.0) * delta
        + 0.5
    )

    # Expansao do offset em funcao de p
    a1 = 2.0 * (
        h1 * v1
        + h2 * vp0 * (1.0 + 2.0 * delta)
    )

    a3 = (
        h1 * v1**3
        + 2.0 * h2 * vp0**3 * C3
    )

    # Coeficientes da expansao do tempo
    A2 = t0 / a1

    A4 = (
        1.0 / (4.0 * a1**2)
        - t0 * a3 / (2.0 * a1**4)
    )

    # Velocidade NMO efetiva
    vnmo2 = vp0 * np.sqrt(
        1.0 + 2.0 * delta
    )

    vnmo_eff = np.sqrt(
        (
            t01 * v1**2
            + t02 * vnmo2**2
        ) / t0
    )

    # Verificacao independente de A2
    A2_nmo = 1.0 / vnmo_eff**2

    print(f"\nModelo {name}")
    print("-" * 45)

    print(f"Epsilon = {epsilon:.4f}")
    print(f"Delta   = {delta:.4f}")

    print(f"B  = {B:.10e}")
    print(f"C3 = {C3:.10e}")

    print(f"a1 = {a1:.10e}")
    print(f"a3 = {a3:.10e}")

    print(f"A2 = {A2:.10e}")
    print(f"A4 = {A4:.10e}")

    print(f"Vnmo efetiva = {vnmo_eff:.6f} m/s")

    print(
        f"Diferenca em A2 = "
        f"{abs(A2 - A2_nmo):.10e}"
    )


print("\nCalculo dos coeficientes finalizado.")
