
import numpy as np

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.raytracing.vti_layered import mixed_reflection_offset

material = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.15,
    delta=0.08,
)

h1 = 500.0
v1 = 2000.0
h2 = 500.0

# Coeficientes analíticos
a1 = 4.9e6
a3_analytical = 1.982083333333333e13

# Parâmetros do raio próximos da vertical
p_values = np.linspace(1e-5, 5e-5, 30)

offsets = np.array([
    mixed_reflection_offset(
        p,
        h1,
        v1,
        h2,
        material,
    )
    for p in p_values
])

# Removemos o termo linear conhecido.
# Ajustamos a3 e o próximo termo a5 para reduzir
# a influência da truncagem da série.
residual = offsets - a1 * p_values

matrix = np.column_stack([
    p_values**3,
    p_values**5,
])

# Escalonamento das colunas para estabilidade numérica
scales = np.linalg.norm(matrix, axis=0)
coefficients_scaled = np.linalg.lstsq(
    matrix / scales,
    residual,
    rcond=None,
)[0]

a3_numerical = coefficients_scaled[0] / scales[0]

relative_error = (
    abs(a3_numerical - a3_analytical)
    / abs(a3_analytical)
    * 100.0
)

print(f"a3 analitico = {a3_analytical:.10e}")
print(f"a3 numerico = {a3_numerical:.10e}")
print(f"Diferenca relativa = {relative_error:.6f}%")
