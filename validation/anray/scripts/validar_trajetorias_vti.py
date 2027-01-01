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
import numpy as np

from pyseislab.elastic.vti_material import VTIMaterial
from pyseislab.raytracing.vti_layered import (
    ray_parameter_from_offset,
    isotropic_layer_contribution,
    vti_layer_contribution,
)

MODELOS = {
    "VTI-1": (0.05, 0.02),
    "VTI-2": (0.10, 0.05),
    "VTI-3": (0.15, 0.08),
    "VTI-4": (0.20, 0.10),
}


def ler_lu1(caminho):
    """Extrai blocos de trajetorias do ANRAY."""
    with open(caminho) as arquivo:
        linhas = arquivo.readlines()

    trajetorias = {}
    i = 0

    while i < len(linhas):
        partes = linhas[i].split()

        # Cabecalho de cada raio: numero de pontos, receptor
        if len(partes) != 2:
            i += 1
            continue

        try:
            n, receptor = map(int, partes)
        except ValueError:
            i += 1
            continue

        if not (5 <= n <= 5000 and 2 <= receptor <= 13):
            i += 1
            continue

        if i + n >= len(linhas):
            i += 1
            continue

        pontos = []

        for linha in linhas[i + 1:i + 1 + n]:
            try:
                valores = [float(v) for v in linha.split()]
            except ValueError:
                break

            if len(valores) != 16:
                break

            pontos.append(valores)

        if len(pontos) == n:
            if receptor in trajetorias:
                raise RuntimeError(
                    f"Receptor duplicado: {receptor}"
                )

            trajetorias[receptor] = np.array(pontos)
            i += n + 1
        else:
            i += 1

    return trajetorias


def pontos_principais_anray(raio):
    """Seleciona interfaces descendente e ascendente."""
    x = (raio[:, 1] - raio[0, 1]) * 1000.0
    z = raio[:, 3] * 1000.0

    # Precisao impressa de z no arquivo LU1
    indices_300 = np.where(
        np.isclose(z, 300.0, atol=0.01)
    )[0]

    indices_600 = np.where(
        np.isclose(z, 600.0, atol=0.01)
    )[0]

    if len(indices_300) < 2 or len(indices_600) < 1:
        raise ValueError(
            "Interfaces nao encontradas na trajetoria."
        )

    return {
        "entrada": x[indices_300[0]],
        "reflexao": x[indices_600[0]],
        "saida": x[indices_300[-1]],
        "receptor": x[-1],
        "p": raio[0, 4],  # s/km
    }


def pontos_pyseislab(offset, material):
    """Usa as contribuicoes do solver existente."""
    p = ray_parameter_from_offset(
        offset=offset,
        iso_thickness=300.0,
        iso_velocity=2000.0,
        vti_thickness=300.0,
        vti_material=material,
    )

    dx_iso, _ = isotropic_layer_contribution(
        thickness=300.0,
        velocity=2000.0,
        p=p,
    )

    dx_vti, _ = vti_layer_contribution(
        thickness=300.0,
        material=material,
        p=p,
    )

    return {
        "entrada": dx_iso,
        "reflexao": dx_iso + dx_vti,
        "saida": dx_iso + 2.0 * dx_vti,
        "receptor": 2.0 * (dx_iso + dx_vti),
        "p": p * 1000.0,  # s/km
    }


registros = []

for modelo, (epsilon, delta) in MODELOS.items():
    material = VTIMaterial(
        vp0=2500.0,
        vs0=1250.0,
        rho=2400.0,
        epsilon=epsilon,
        delta=delta,
    )

    numero = modelo.split("-")[1]
    caminho = RAW_DIR / f"lu1_vti{numero}.iso"

    trajetorias = ler_lu1(caminho)

    print(f"\n{modelo}: {len(trajetorias)} raios encontrados")

    if len(trajetorias) != 12:
        raise RuntimeError(
            f"{modelo}: esperados 12 raios, "
            f"encontrados {len(trajetorias)}"
        )

    erros_espaciais = []
    erros_p = []

    for receptor, raio in sorted(trajetorias.items()):
        anray = pontos_principais_anray(raio)
        py = pontos_pyseislab(
            anray["receptor"], material
        )

        erros = {
            nome: py[nome] - anray[nome]
            for nome in ("entrada", "reflexao", "saida")
        }

        erro_p = py["p"] - anray["p"]

        erros_espaciais.extend(erros.values())
        erros_p.append(erro_p)

        registros.append([
            modelo,
            epsilon,
            delta,
            receptor,
            anray["receptor"],
            anray["p"],
            py["p"],
            erro_p,
            anray["entrada"],
            py["entrada"],
            erros["entrada"],
            anray["reflexao"],
            py["reflexao"],
            erros["reflexao"],
            anray["saida"],
            py["saida"],
            erros["saida"],
        ])

    e = np.array(erros_espaciais)
    ep = np.array(erros_p)

    print(
        f"MAE espacial: {np.mean(np.abs(e)):.5f} m"
    )
    print(
        f"RMSE espacial: {np.sqrt(np.mean(e**2)):.5f} m"
    )
    print(
        f"Erro espacial maximo: {np.max(np.abs(e)):.5f} m"
    )
    print(
        f"MAE de p: {np.mean(np.abs(ep)):.8f} s/km"
    )

colunas = [
    "Modelo", "Epsilon", "Delta", "Receptor",
    "Offset_efetivo_m",
    "p_ANRAY_s_km", "p_PySeisLab_s_km",
    "Erro_p_s_km",
    "Entrada_ANRAY_m", "Entrada_PySeisLab_m",
    "Erro_entrada_m",
    "Reflexao_ANRAY_m", "Reflexao_PySeisLab_m",
    "Erro_reflexao_m",
    "Saida_ANRAY_m", "Saida_PySeisLab_m",
    "Erro_saida_m",
]

with open(
    RESULTS_DIR / "validacao_geometrica_vti.csv",
    "w",
    newline="",
) as arquivo:
    writer = csv.writer(arquivo)
    writer.writerow(colunas)
    writer.writerows(registros)

print("\nValidacao geometrica concluida.")
print("Arquivo: validacao_geometrica_vti.csv")
