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


import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

PASTA = FIGURES_DIR

def gerar_tabela(titulo, colunas, linhas, arquivo, larguras):
    fig, ax = plt.subplots(figsize=(12, 3.8))
    ax.axis("off")

    fig.text(
        0.5, 0.91, titulo,
        ha="center", va="center",
        fontsize=16, fontweight="bold"
    )

    tabela = ax.table(
        cellText=linhas,
        colLabels=colunas,
        colWidths=larguras,
        cellLoc="center",
        bbox=[0.02, 0.12, 0.96, 0.65]
    )

    tabela.auto_set_font_size(False)
    tabela.set_fontsize(11)

    for (linha, coluna), celula in tabela.get_celld().items():
        celula.set_edgecolor("#CED8E3")
        celula.set_linewidth(0.8)

        if linha == 0:
            celula.set_facecolor("#17365D")
            celula.get_text().set_color("white")
            celula.get_text().set_weight("bold")
        elif linha % 2 == 0:
            celula.set_facecolor("#EAF1F8")
        else:
            celula.set_facecolor("white")

    fig.savefig(
        (DIAGNOSTICS_DIR if arquivo == "diagnostico_anray.png" else PASTA) / arquivo,
        dpi=250,
        bbox_inches="tight",
        facecolor="white"
    )
    plt.close(fig)


gerar_tabela(
    "PySeisLab vs. ANRAY - Validacao Cinematica",
    [
        "Modelo",
        "MAE tempo de transito (ms)",
        "Erro espacial medio (m)"
    ],
    [
        ["VTI-1", "0,000560", "0,0270"],
        ["VTI-2", "0,000713", "0,0284"],
        ["VTI-3", "0,000451", "0,0203"],
        ["VTI-4", "0,000369", "0,0323"],
    ],
    "validacao_pyseislab.png",
    [0.20, 0.42, 0.38]
)

gerar_tabela(
    "ANRAY - Diagnostico Numerico IEEE",
    ["Rotina", "Evento", "Valor identificado"],
    [
        ["POLRT", "Underflow", "-1,5661 x 10^-53"],
        ["TRANSL", "Denormal", "-5,7397 x 10^-42"],
        ["POLRT", "Denormal", "-1,3769 x 10^-308"],
    ],
    "diagnostico_anray.png",
    [0.25, 0.25, 0.50]
)

print("Tabelas PNG geradas com sucesso!")
