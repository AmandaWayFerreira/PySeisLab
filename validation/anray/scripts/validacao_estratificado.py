from pathlib import Path

# Configuracao dos diretorios
BASE_DIR = Path(__file__).resolve().parents[1]

MODELS_DIR = BASE_DIR / "models"
RAW_DIR = BASE_DIR / "raw_outputs"

OUTPUT_DIR = BASE_DIR / "reproduced"

RESULTS_DIR = OUTPUT_DIR / "results"
FIGURES_DIR = OUTPUT_DIR / "figures"
GENERATED_MODELS_DIR = OUTPUT_DIR / "models"
DIAGNOSTICS_DIR = OUTPUT_DIR / "diagnostics"

for diretorio in (
    RESULTS_DIR,
    FIGURES_DIR,
    GENERATED_MODELS_DIR,
    DIAGNOSTICS_DIR
):
    diretorio.mkdir(parents=True, exist_ok=True)



import csv
import re
import numpy as np
import matplotlib.pyplot as plt

from pyseislab.raytracing.layered import (
    layered_reflection_travel_time,
    find_ray_parameter_bisection,
)

# Duas camadas acima do refletor
ESPESSURAS = [300.0, 300.0]
VELOCIDADES = [2000.0, 2500.0]

# 1. Afastamentos solicitados e efetivos do ANRAY
geometria = {}

with open(RAW_DIR / "anray_estratificado.out") as arquivo:
    for linha in arquivo:
        partes = linha.split()

        if len(partes) != 13:
            continue

        try:
            solicitado = float(partes[0])
            efetivo = float(partes[1])
            receptor = int(partes[-2])

            # Aceitar as chegadas P, sem restringir
            # o terceiro codigo numerico.
            if (
                partes[-5] == "3"
                and partes[-4] == "1"
                and 1 <= receptor <= 13
                and abs(solicitado - receptor * 0.1) < 1e-4
            ):
                if receptor in geometria:
                    raise RuntimeError(
                        f"Receptor duplicado: {receptor}"
                    )

                geometria[receptor] = (
                    solicitado * 1000,
                    efetivo * 1000,
                )
        except ValueError:
            continue

# 2. Tempos com maior precisao do LU2
tempos = {}
padrao = re.compile(
    r"^\s*1\s+(\d+)\s+(\d+\.\d+)"
)

with open(RAW_DIR / "lu2_estratificado.iso") as arquivo:
    for linha in arquivo:
        resultado = padrao.match(linha)

        if resultado:
            receptor = int(resultado.group(1))
            if 1 <= receptor <= 13:
                if receptor in tempos:
                    raise RuntimeError(
                        f"Tempo duplicado: {receptor}"
                    )
                tempos[receptor] = float(
                    resultado.group(2)
                )

# 3. Cruzamento e calculos
receptores = sorted(set(geometria) & set(tempos))

print("Registros OUT:", len(geometria))
print("Registros LU2:", len(tempos))
print("Receptores comuns:", receptores)

if len(receptores) != 12:
    raise RuntimeError(
        "Esperadas 12 chegadas. Verifique OUT e LU2."
    )

registros = []

for receptor in receptores:
    x_pedido, x_efetivo = geometria[receptor]
    t_anray = tempos[receptor]

    p = find_ray_parameter_bisection(
        ESPESSURAS,
        VELOCIDADES,
        x_efetivo / 2,
    )

    t_py = layered_reflection_travel_time(
        ESPESSURAS,
        VELOCIDADES,
        x_efetivo,
    )

    residuo_ms = (t_py - t_anray) * 1000
    erro_relativo = abs(t_py - t_anray) / t_anray * 100

    registros.append([
        receptor,
        x_pedido,
        x_efetivo,
        x_efetivo - x_pedido,
        p,
        t_anray,
        t_py,
        residuo_ms,
        erro_relativo,
    ])

# 4. Estatisticas
residuos = np.array([r[7] for r in registros])
relativos = np.array([r[8] for r in registros])

mae = np.mean(np.abs(residuos))
rmse = np.sqrt(np.mean(residuos**2))
maximo = np.max(np.abs(residuos))
mre = np.mean(relativos)

print("\nVALIDACAO ISOTROPICA ESTRATIFICADA")
print("-" * 95)

for r in registros:
    print(
        f"Receptor {r[0]:2d} | "
        f"X solicitado: {r[1]:7.2f} m | "
        f"X efetivo: {r[2]:7.2f} m | "
        f"ANRAY: {r[5]:.7f} s | "
        f"PySeisLab: {r[6]:.7f} s | "
        f"Residuo: {r[7]:+.6f} ms"
    )

print("\nRESULTADOS ESTATISTICOS")
print(f"MAE: {mae:.8f} ms")
print(f"RMSE: {rmse:.8f} ms")
print(f"Erro absoluto maximo: {maximo:.8f} ms")
print(f"Erro relativo medio: {mre:.8f} %")

# 5. Salvar CSV
colunas = [
    "Receptor",
    "X_solicitado_m",
    "X_efetivo_m",
    "Desvio_espacial_m",
    "Parametro_raio_s_m",
    "Tempo_ANRAY_s",
    "Tempo_PySeisLab_s",
    "Residuo_ms",
    "Erro_relativo_percentual",
]

with open(
    RESULTS_DIR / "validacao_estratificado.csv",
    "w",
    newline="",
) as arquivo:
    writer = csv.writer(arquivo)
    writer.writerow(colunas)
    writer.writerows(registros)

# 6. Grafico de residuos
x = np.array([r[2] for r in registros])

fig, ax = plt.subplots(figsize=(9, 5))

ax.plot(x, residuos, "o-", label="PySeisLab - ANRAY")
ax.axhline(0, color="black", linestyle="--")

ax.set_xlabel("Afastamento efetivo (m)")
ax.set_ylabel("Residuo de tempo (ms)")
ax.set_title("Validacao isotropica estratificada")
ax.grid(alpha=0.3)
ax.legend()

plt.tight_layout()
plt.savefig(
    FIGURES_DIR / "validacao_estratificado.png",
    dpi=300,
)
plt.close()

print("\nCSV e grafico salvos.")
