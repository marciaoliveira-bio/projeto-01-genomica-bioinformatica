from pathlib import Path
import csv
import matplotlib.pyplot as plt


# ============================================================
# CONFIGURAÇÃO
# ============================================================

BASE_DIR = Path(__file__).resolve().parent.parent

ARQUIVO_CSV = (
    BASE_DIR / "resultados" / "perfil_molecular_final.csv"
)

PASTA_FIGURAS = BASE_DIR / "resultados" / "figuras"

PASTA_FIGURAS.mkdir(parents=True, exist_ok=True)


# ============================================================
# LEITURA E VALIDAÇÃO DOS DADOS
# ============================================================

if not ARQUIVO_CSV.exists():
    raise FileNotFoundError(
        f"CSV não encontrado: {ARQUIVO_CSV}"
    )

with open(
    ARQUIVO_CSV,
    "r",
    encoding="utf-8-sig",
    newline=""
) as arquivo:

    dados = list(csv.DictReader(arquivo))

if not dados:
    raise ValueError("O CSV não contém registros.")

campos_obrigatorios = [
    "Gene",
    "Protein_aa",
    "Molecular_Weight_Da",
    "pI",
    "GRAVY",
    "Instability_Index"
]

for campo in campos_obrigatorios:
    if campo not in dados[0]:
        raise ValueError(
            f"Coluna obrigatória ausente: {campo}"
        )


genes = [linha["Gene"] for linha in dados]

comprimentos = [
    int(linha["Protein_aa"]) for linha in dados
]

pesos = [
    float(linha["Molecular_Weight_Da"]) for linha in dados
]

pis = [
    float(linha["pI"]) for linha in dados
]

gravys = [
    float(linha["GRAVY"]) for linha in dados
]

instabilidades = [
    float(linha["Instability_Index"]) for linha in dados
]


# ============================================================
# FUNÇÃO DE CONFIGURAÇÃO
# ============================================================

def configurar_grafico(titulo, xlabel, ylabel):

    plt.figure(figsize=(9, 6))

    plt.title(
        titulo,
        fontsize=14,
        fontweight="bold",
        pad=15
    )

    plt.xlabel(xlabel, fontsize=11)
    plt.ylabel(ylabel, fontsize=11)

    plt.grid(
        axis="y",
        linestyle="--",
        linewidth=0.6,
        alpha=0.5
    )

    plt.xticks(fontsize=10)
    plt.yticks(fontsize=10)

    plt.tight_layout()


def adicionar_rotulos(barras, valores, formato):

    for barra, valor in zip(barras, valores):

        plt.text(
            barra.get_x() + barra.get_width() / 2,
            barra.get_height(),
            formato.format(valor),
            ha="center",
            va="bottom",
            fontsize=9
        )


def salvar_figura(nome):

    plt.savefig(
        PASTA_FIGURAS / nome,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()


# ============================================================
# 1. COMPRIMENTO PROTEICO
# ============================================================

configurar_grafico(
    "Comprimento das proteínas",
    "Gene",
    "Número de aminoácidos"
)

barras = plt.bar(genes, comprimentos)

adicionar_rotulos(barras, comprimentos, "{:.0f}")

salvar_figura("comprimento_proteinas.png")


# ============================================================
# 2. MASSA MOLECULAR
# ============================================================

configurar_grafico(
    "Massa molecular das proteínas",
    "Gene",
    "Massa molecular (Da)"
)

barras = plt.bar(genes, pesos)

adicionar_rotulos(barras, pesos, "{:,.2f}")

salvar_figura("peso_molecular.png")


# ============================================================
# 3. PONTO ISOELÉTRICO
# ============================================================

configurar_grafico(
    "Ponto isoelétrico das proteínas",
    "Gene",
    "Ponto isoelétrico (pI)"
)

barras = plt.bar(genes, pis)

adicionar_rotulos(barras, pis, "{:.2f}")

salvar_figura("ponto_isoeletrico.png")


# ============================================================
# 4. GRAVY
# ============================================================

configurar_grafico(
    "Perfil de hidropaticidade das proteínas",
    "Gene",
    "GRAVY"
)

barras = plt.bar(genes, gravys)

plt.axhline(
    0,
    linewidth=0.9
)

for barra, valor in zip(barras, gravys):

    deslocamento = 0.03 if valor >= 0 else -0.03

    plt.text(
        barra.get_x() + barra.get_width() / 2,
        valor + deslocamento,
        f"{valor:.4f}",
        ha="center",
        va="bottom" if valor >= 0 else "top",
        fontsize=9
    )

salvar_figura("gravy.png")


# ============================================================
# 5. ÍNDICE DE INSTABILIDADE
# ============================================================

configurar_grafico(
    "Índice teórico de instabilidade das proteínas",
    "Gene",
    "Índice de instabilidade"
)

barras = plt.bar(genes, instabilidades)

adicionar_rotulos(barras, instabilidades, "{:.2f}")

plt.axhline(
    40,
    linestyle="--",
    linewidth=1,
    label="Referência teórica: 40"
)

plt.legend()

salvar_figura("indice_instabilidade.png")


# ============================================================
# FINALIZAÇÃO
# ============================================================

print("=" * 65)
print("VISUALIZAÇÕES GERADAS COM SUCESSO")
print("=" * 65)

print("\nGenes representados:", ", ".join(genes))

print("\nFiguras geradas:")

for figura in sorted(PASTA_FIGURAS.glob("*.png")):
    print(f"- {figura.name}")

print(f"\nDiretório: {PASTA_FIGURAS}")
print("\nResolução de exportação: 300 dpi")
