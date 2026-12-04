
import math

# Modelo isotrópico–VTI
h1, vp1 = 500.0, 2000.0
h2, vp2 = 500.0, 2500.0

epsilon1, delta1 = 0.0, 0.0
epsilon2, delta2 = 0.15, 0.08

# Tempos verticais de ida e volta
t01 = 2.0 * h1 / vp1
t02 = 2.0 * h2 / vp2
t0 = t01 + t02

# Velocidades NMO intervalares
vnmo1 = vp1 * math.sqrt(1.0 + 2.0 * delta1)
vnmo2 = vp2 * math.sqrt(1.0 + 2.0 * delta2)

# Parâmetros de anelipticidade
eta1 = (epsilon1 - delta1) / (1.0 + 2.0 * delta1)
eta2 = (epsilon2 - delta2) / (1.0 + 2.0 * delta2)

# Velocidade NMO efetiva
vnmo_eff = math.sqrt(
    (t01 * vnmo1**2 + t02 * vnmo2**2) / t0
)

# Parâmetro não hiperbólico efetivo
eta_eff = (
    (
        t01 * vnmo1**4 * (1.0 + 8.0 * eta1)
        + t02 * vnmo2**4 * (1.0 + 8.0 * eta2)
    )
    / (t0 * vnmo_eff**4)
    - 1.0
) / 8.0

# Coeficiente A4 da aproximação clássica
A4_eta = -2.0 * eta_eff / (
    t0**2 * vnmo_eff**4
)

# Resultado anterior da expansão de Christoffel
A4_christoffel = -5.8664210612e-15

difference = abs(A4_christoffel - A4_eta)
relative_difference = 100.0 * difference / abs(A4_eta)

print(f"t0 = {t0:.6f} s")
print(f"Vnmo efetiva = {vnmo_eff:.6f} m/s")
print(f"eta da camada VTI = {eta2:.10f}")
print(f"eta efetivo = {eta_eff:.10f}")
print(f"A4 (eta efetivo) = {A4_eta:.10e}")
print(f"A4 (Christoffel) = {A4_christoffel:.10e}")
print(f"Diferenca relativa = {relative_difference:.4f}%")
