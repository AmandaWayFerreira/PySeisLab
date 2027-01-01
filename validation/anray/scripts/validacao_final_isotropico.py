
import csv
import re
from pathlib import Path

import numpy as np
import matplotlib.pyplot as plt

from pyseislab.raytracing.layered import (
    layered_reflection_travel_time
)


# ============================================================
# 0. CONFIGURACAO DOS DIRETORIOS
# ============================================================

BASE_DIR = Path(__file__).resolve().parents[1]

RAW_DIR = BASE_DIR / "raw_outputs"

OUTPUT_DIR = BASE_DIR / "reproduced"
RESULTS_DIR = OUTPUT_DIR / "results"
FIGURES_DIR = OUTPUT_DIR / "figures"

RESULTS_DIR.mkdir(parents=True, exist_ok=True)
FIGURES_DIR.mkdir(parents=True, exist_ok=True)


# ============================================================
# 1. PARAMETROS DO MODELO ISOTROPICO
# ============================================================

# Modelo isotropico: refletor a 500 m
ESPESSURAS = [500.0]
VELOCIDADES = [2000.0]


# ============================================================
# 2. LEITURA DOS AFASTAMENTOS DO RELATORIO ANRAY
# ============================================================

# Unidade original: km
geometria = {}

with open(RAW_DIR / "anray_superficie.out") as arquivo:
    for linha in arquivo:
        partes = linha.split()

        if len(partes) != 13:
            continue

        try:
            solicitado = float(partes[0])
            efetivo = float(partes[1])
            receptor = int(partes[-2])

            # Identificar registros de chegada
            if (
                partes[-5:-2] == ["3", "1", "1"]
                and 1 <= receptor <= 13
                and abs(solicitado - receptor * 0.1)
                < 0.0001
            ):
                geometria[receptor] = (
                    solicitado * 1000,
                    efetivo * 1000
                )

        except ValueError:
            continue


# ============================================================
# 3. LEITURA DOS TEMPOS DE TRANSITO DO LU2
# ============================================================

tempos = {}

padrao = re.compile(
    r"^\s*1\s+(\d+)\s+(\d+\.\d+)"
)

with open(RAW_DIR / "lu2_superficie.iso") as arquivo:
    for linha in arquivo:
        resultado = padrao.match(linha)

        if resultado:
            receptor = int(resultado.group(1))

            if 1 <= receptor <= 13:
                tempos[receptor] = float(
                    resultado.group(2)
                )


# ============================================================
# 4. ASSOCIACAO DOS REGISTROS E COMPARACAO
# ============================================================

registros = []

for receptor in sorted(set(geometria) & set(tempos)):

    x_solicitado, x_efetivo = geometria[receptor]
    t_anray = tempos[receptor]

    # Tempo calculado pelo PySeisLab
    t_py = layered_reflection_travel_time(
        ESPESSURAS,
        VELOCIDADES,
        x_efetivo
    )

    # Solucao analitica para o modelo isotropico
    t_analitico = np.sqrt(
        (2 * 500.0)**2 + x_efetivo**2
    ) / 2000.0

    # Residuo em milissegundos
    residuo_ms = (t_py - t_anray) * 1000

    registros.append([
        receptor,
        x_solicitado,
        x_efetivo,
        x_efetivo - x_solicitado,
        t_anray,
        t_py,
        t_analitico,
        residuo_ms,
        abs(residuo_ms) / t_anray / 1000 * 100
    ])


if not registros:
    raise RuntimeError(
        "Nenhum receptor foi associado entre OUT e LU2."
    )

if len(registros) != 12:
    print(
        "ATENCAO: esperadas 12 chegadas; "
        f"encontradas {len(registros)}."
    )


# ============================================================
# 5. CALCULO DAS METRICAS DE ERRO
# ============================================================

residuos = np.array([r[7] for r in registros])
relativos = np.array([r[8] for r in registros])

mae = np.mean(np.abs(residuos))
rmse = np.sqrt(np.mean(residuos**2))
maximo = np.max(np.abs(residuos))
mre = np.mean(relativos)


# ============================================================
# 6. APRESENTACAO DOS RESULTADOS
# ============================================================

print("\nVALIDACAO ISOTROPICA CORRIGIDA")
print("-" * 90)

for r in registros:
    print(
        f"Receptor {r[0]:2d} | "
        f"X solicitado: {r[1]:7.2f} m | "
        f"X efetivo: {r[2]:7.2f} m | "
        f"Residuo: {r[7]:+.6f} ms"
    )

print("\nRESULTADOS ESTATISTICOS")
print(f"Receptores comparados: {len(registros)}")
print(f"MAE: {mae:.8f} ms")
print(f"RMSE: {rmse:.8f} ms")
print(f"Erro absoluto maximo: {maximo:.8f} ms")
print(f"Erro relativo medio: {mre:.8f} %")


# ============================================================
# 7. EXPORTACAO DOS RESULTADOS EM CSV
# ============================================================

colunas = [
    "Receptor",
    "X_solicitado_m",
    "X_efetivo_m",
    "Desvio_espacial_m",
    "Tempo_ANRAY_s",
    "Tempo_PySeisLab_s",
    "Tempo_Analitico_s",
    "Residuo_ms",
    "Erro_relativo_percentual"
]

csv_path = RESULTS_DIR / "validacao_final_isotropico.csv"

with open(
    csv_path,
    "w",
    newline=""
) as arquivo:

    writer = csv.writer(arquivo)
    writer.writerow(colunas)
    writer.writerows(registros)


# ============================================================
# 8. GERACAO DO GRAFICO DOS RESIDUOS
# ============================================================

x = np.array([r[2] for r in registros])

fig, ax = plt.subplots(figsize=(9, 5))

ax.plot(
    x,
    residuos,
    "o-",
    label="PySeisLab - ANRAY"
)

ax.axhline(
    0,
    color="black",
    linestyle="--",
    linewidth=1
)

ax.set_xlabel("Afastamento efetivo (m)")
ax.set_ylabel("Residuo de tempo (ms)")

ax.set_title(
    "ANRAY x PySeisLab: geometria corrigida"
)

ax.grid(alpha=0.3)
ax.legend()

plt.tight_layout()

figure_path = FIGURES_DIR / "validacao_final_isotropico.png"

plt.savefig(
    figure_path,
    dpi=300
)

plt.close()


# ============================================================
# 9. INFORMACOES DOS ARQUIVOS GERADOS
# ============================================================

print("\nArquivos CSV e PNG salvos.")

print(f"\nCSV: {csv_path}")
print(f"PNG: {figure_path}")

print("\nValidacao isotropica concluida.")
