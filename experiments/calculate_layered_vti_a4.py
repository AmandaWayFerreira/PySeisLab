
import math

from pyseislab.elastic.vti_material import VTIMaterial

# Camada 1: isotrópica
h1 = 500.0
v1 = 2000.0

# Camada 2: VTI
h2 = 500.0

material = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2300.0,
    epsilon=0.15,
    delta=0.08,
)


vp0 = material.vp0
delta = material.delta

c11 = material.c11
c33 = material.c33
c55 = material.c55
c13 = material.c13

# Coeficientes da expansão de Christoffel
D = c33 - c55
K = c13 + c55
Q = K**2 / D


B = 0.5 * (
    (
        D / 3.0
        - Q / 3.0
        + (Q / D) * (c11 - c55)
        - Q**2 / D
    ) / c33
    - delta**2
)


C3 = (
    4.0 * B
    + 4.0 * delta**2
    + (10.0 / 3.0) * delta
    + 0.5
)


# Coeficientes da expansão do offset
a1 = 2.0 * (
    h1 * v1
    + h2 * vp0 * (1.0 + 2.0 * delta)
)

a3 = (
    h1 * v1**3
    + 2.0 * h2 * vp0**3 * C3
)

# Tempo vertical
t0 = 2.0 * h1 / v1 + 2.0 * h2 / vp0

# Coeficientes da expansão de t²(x)
A2 = t0 / a1

A4 = (
    1.0 / (4.0 * a1**2)
    - t0 * a3 / (2.0 * a1**4)
)

vnmo_eff = math.sqrt(1.0 / A2)

print(f"B = {B:.10f}")
print(f"C3 = {C3:.10f}")
print(f"a1 = {a1:.6e}")
print(f"a3 = {a3:.6e}")
print(f"A2 = {A2:.10e}")
print(f"A4 = {A4:.10e}")
print(f"Vnmo efetiva = {vnmo_eff:.4f} m/s")
