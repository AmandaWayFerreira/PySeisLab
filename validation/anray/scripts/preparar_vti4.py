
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



from pyseislab.elastic.vti_material import VTIMaterial

entrada = MODELS_DIR / "anray_iso_estratificado.dat"
saida = GENERATED_MODELS_DIR / "anray_vti4.dat"

material = VTIMaterial(
    vp0=2500.0,
    vs0=1250.0,
    rho=2400.0,
    epsilon=0.20,
    delta=0.10,
)

# Rigidez normalizada em km²/s²
fator = material.rho * 1e6

a11 = material.c11 / fator
a13 = material.c13 / fator
a33 = material.c33 / fator
a55 = material.c55 / fator

# Hipotese adicional: gamma = 0
a66 = a55
a12 = a11 - 2.0 * a66

# Triangulo superior, no formato do ANRAY
matriz = [
    [a11, a12, a13, 0, 0, 0],
    [0, a11, a13, 0, 0, 0],
    [0, 0, a33, 0, 0, 0],
    [0, 0, 0, a55, 0, 0],
    [0, 0, 0, 0, a55, 0],
    [0, 0, 0, 0, 0, a66],
]

bloco_matriz = "\n".join(
    " ".join(f"{valor:.10f}" for valor in linha)
    for linha in matriz
)

# Entrada anisotropica da segunda camada:
# IANI=1; angulos de orientacao nulos
bloco_vti = (
    "1 0. 0. 0. 0. 0. 0.\n"
    + bloco_matriz + "\n"
    + bloco_matriz
)

texto = entrada.read_text()

# Trecho da segunda camada no modelo anterior
antigo = (
    "0 /\n"
    "6.25 1.5625\n"
    "6.25 1.5625\n"
    "0 /"
)

novo = bloco_vti + "\n0 /"

if texto.count(antigo) != 1:
    raise RuntimeError(
        "Bloco da segunda camada nao localizado "
        "exatamente uma vez. Confira o arquivo original."
    )

texto = texto.replace(antigo, novo, 1)
texto = texto.replace(
    "ISO: THREE HORIZONTAL LAYERS",
    "VTI-4: ISOTROPIC / VTI / ISOTROPIC",
    1,
)

saida.write_text(texto)

print("Modelo criado:", saida)
print("\nMatriz normalizada:")
print(bloco_matriz)
