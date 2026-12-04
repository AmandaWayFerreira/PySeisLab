
import numpy as np

from pyseislab.elastic.vti_material import VTIMaterial

material = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.15,
    delta=0.08,
)

# Pequenos ângulos, em radianos
theta = np.linspace(0.01, 0.15, 30)

vp = []

for angle in theta:
    nx = np.sin(angle)
    nz = np.cos(angle)

    # Matriz de Christoffel no plano x-z
    gamma = np.array([
        [
            material.c11 * nx**2
            + material.c55 * nz**2,

            (material.c13 + material.c55)
            * nx * nz,
        ],
        [
            (material.c13 + material.c55)
            * nx * nz,

            material.c55 * nx**2
            + material.c33 * nz**2,
        ],
    ])

    eigenvalues = np.linalg.eigvalsh(gamma)

    vp_qp = np.sqrt(
        eigenvalues[-1] / material.rho
    )

    vp.append(vp_qp)

vp = np.array(vp)

# Ajuste em theta², theta⁴, theta⁶ e theta⁸.
# O termo theta² é fixado pelo delta conhecido.
residual = (
    vp / material.vp0
    - 1.0
    - material.delta * theta**2
)

matrix = np.column_stack([
    theta**4,
    theta**6,
    theta**8,
])

B_numerical, c6, c8 = np.linalg.lstsq(
    matrix, residual, rcond=None
)[0]

B_analytical = 0.0550666667

print(f"B analitico = {B_analytical:.10f}")
print(f"B numerico = {B_numerical:.10f}")
print(
    "Diferenca absoluta = "
    f"{abs(B_numerical - B_analytical):.3e}"
)
