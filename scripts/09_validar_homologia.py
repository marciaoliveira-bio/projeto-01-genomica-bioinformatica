from Bio import SeqIO
from Bio.Align import PairwiseAligner, substitution_matrices
from pathlib import Path
import csv

# ============================================================
# CONFIGURACAO
# ============================================================

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
RESULTADOS_DIR = BASE_DIR / "resultados"
ALINHAMENTOS_DIR = RESULTADOS_DIR / "alinhamentos_blosum62"
VALIDACAO_DIR = BASE_DIR / "validacao"

ALINHAMENTOS_DIR.mkdir(parents=True, exist_ok=True)
VALIDACAO_DIR.mkdir(parents=True, exist_ok=True)

ARQUIVO_CSV = RESULTADOS_DIR / "resultados_blosum62.csv"
ARQUIVO_RELATORIO = VALIDACAO_DIR / "validacao_final.txt"

ARQUIVOS = {
    "HBB": DATA_DIR / "HBB_NM_000518.5.gb",
    "HBA1": DATA_DIR / "HBA1_NM_000558.5.gb",
    "VHL": DATA_DIR / "VHL_NM_000551.4.gb",
}

ACESSOS_PROTEICOS = {
    "HBB": "NP_000509.1",
    "HBA1": "NP_000549.1",
    "VHL": "NP_000542.1",
}

COMPARACOES = [
    ("HBB", "HBA1"),
    ("HBB", "VHL"),
    ("HBA1", "VHL"),
]

# ============================================================
# LEITURA E VALIDACAO DAS SEQUENCIAS
# ============================================================

def obter_proteina(arquivo):
    registro = SeqIO.read(arquivo, "genbank")

    cds_features = [
        feature for feature in registro.features
        if feature.type == "CDS"
    ]

    if not cds_features:
        raise ValueError(f"Nenhuma CDS encontrada em {arquivo.name}.")

    if len(cds_features) != 1:
        raise ValueError(
            f"Esperada uma CDS em {arquivo.name}; "
            f"foram encontradas {len(cds_features)}."
        )

    feature = cds_features[0]
    traducao = feature.qualifiers.get("translation")

    if not traducao:
        cds = feature.extract(registro.seq)
        traducao_calculada = str(
            cds.translate(
                cds=True,
                table=int(feature.qualifiers.get("transl_table", ["1"])[0])
            )
        )
        return traducao_calculada.rstrip("*")

    return traducao[0].rstrip("*")


# ============================================================
# ALINHAMENTO GLOBAL E METRICAS
# ============================================================

def criar_alinhador():
    alinhador = PairwiseAligner()
    alinhador.mode = "global"
    alinhador.substitution_matrix = substitution_matrices.load("BLOSUM62")
    alinhador.open_gap_score = -10.0
    alinhador.extend_gap_score = -0.5
    return alinhador


def analisar_alinhamento(seq1, seq2, alinhador):
    alinhamento = alinhador.align(seq1, seq2)[0]

    identicas = 0
    posicoes_pareadas = 0

    blocos1, blocos2 = alinhamento.aligned

    for bloco1, bloco2 in zip(blocos1, blocos2):
        inicio1, fim1 = map(int, bloco1)
        inicio2, fim2 = map(int, bloco2)

        tamanho1 = fim1 - inicio1
        tamanho2 = fim2 - inicio2

        if tamanho1 != tamanho2:
            raise ValueError("Blocos alinhados com comprimentos incompatíveis.")

        posicoes_pareadas += tamanho1

        for deslocamento in range(tamanho1):
            if seq1[inicio1 + deslocamento] == seq2[inicio2 + deslocamento]:
                identicas += 1

    total_colunas = int(alinhamento.length)
    colunas_com_gap = total_colunas - posicoes_pareadas

    identidade_pareadas = (
        identicas / posicoes_pareadas * 100
        if posicoes_pareadas else 0.0
    )
    identidade_total = (
        identicas / total_colunas * 100
        if total_colunas else 0.0
    )
    cobertura1 = posicoes_pareadas / len(seq1) * 100
    cobertura2 = posicoes_pareadas / len(seq2) * 100

    return {
        "score": float(alinhamento.score),
        "identicas": identicas,
        "posicoes_pareadas": posicoes_pareadas,
        "total_colunas": total_colunas,
        "colunas_com_gap": colunas_com_gap,
        "identidade_posicoes_pareadas_pct": identidade_pareadas,
        "identidade_total_colunas_pct": identidade_total,
        "cobertura_seq1_pct": cobertura1,
        "cobertura_seq2_pct": cobertura2,
        "representacao": str(alinhamento),
    }


# ============================================================
# EXECUCAO
# ============================================================

def main():
    proteinas = {}

    for gene, arquivo in ARQUIVOS.items():
        if not arquivo.exists():
            raise FileNotFoundError(f"Arquivo nao encontrado: {arquivo}")

        proteinas[gene] = obter_proteina(arquivo)

    alinhador = criar_alinhador()
    linhas_csv = []
    linhas_relatorio = [
        "VALIDACAO POR ALINHAMENTO GLOBAL DE PROTEINAS",
        "=" * 72,
        "Matriz de substituicao: BLOSUM62",
        "Penalidade de abertura de gap: -10.0",
        "Penalidade de extensao de gap: -0.5",
        "Algoritmo: PairwiseAligner (Biopython)",
        "",
        "Identidade nas posicoes pareadas = identicas / posicoes pareadas x 100",
        "Identidade total = identicas / todas as colunas do alinhamento x 100",
        "Cobertura = posicoes pareadas / comprimento da sequencia x 100",
        "Colunas com gap = total de colunas - posicoes pareadas",
        "",
        "COMPRIMENTO DAS SEQUENCIAS",
        "-" * 72,
    ]

    for gene, sequencia in proteinas.items():
        linhas_relatorio.append(
            f"{gene} ({ACESSOS_PROTEICOS[gene]}): {len(sequencia)} aa"
        )

    for gene1, gene2 in COMPARACOES:
        resultado = analisar_alinhamento(
            proteinas[gene1], proteinas[gene2], alinhador
        )

        linha = {
            "comparacao": f"{gene1} x {gene2}",
            "sequencia_1": gene1,
            "acesso_proteina_1": ACESSOS_PROTEICOS[gene1],
            "comprimento_1_aa": len(proteinas[gene1]),
            "sequencia_2": gene2,
            "acesso_proteina_2": ACESSOS_PROTEICOS[gene2],
            "comprimento_2_aa": len(proteinas[gene2]),
            "matriz": "BLOSUM62",
            "gap_abertura": -10.0,
            "gap_extensao": -0.5,
            "score": resultado["score"],
            "posicoes_identicas": resultado["identicas"],
            "posicoes_pareadas": resultado["posicoes_pareadas"],
            "total_colunas": resultado["total_colunas"],
            "colunas_com_gap": resultado["colunas_com_gap"],
            "identidade_posicoes_pareadas_pct": round(
                resultado["identidade_posicoes_pareadas_pct"], 4
            ),
            "identidade_total_colunas_pct": round(
                resultado["identidade_total_colunas_pct"], 4
            ),
            "cobertura_seq1_pct": round(resultado["cobertura_seq1_pct"], 4),
            "cobertura_seq2_pct": round(resultado["cobertura_seq2_pct"], 4),
        }
        linhas_csv.append(linha)

        inicio_comparacao = len(linhas_relatorio)
        linhas_relatorio.extend([
            "",
            "=" * 72,
            f"COMPARACAO: {gene1} x {gene2}",
            "=" * 72,
            f"Score: {resultado['score']:.1f}",
            f"Posicoes identicas: {resultado['identicas']}",
            f"Posicoes pareadas: {resultado['posicoes_pareadas']}",
            f"Total de colunas: {resultado['total_colunas']}",
            f"Colunas com gap: {resultado['colunas_com_gap']}",
            (
                "Identidade nas posicoes pareadas: "
                f"{resultado['identidade_posicoes_pareadas_pct']:.4f}%"
            ),
            (
                "Identidade considerando todas as colunas: "
                f"{resultado['identidade_total_colunas_pct']:.4f}%"
            ),
            f"Cobertura de {gene1}: {resultado['cobertura_seq1_pct']:.4f}%",
            f"Cobertura de {gene2}: {resultado['cobertura_seq2_pct']:.4f}%",
            "",
            resultado["representacao"],
        ])

        arquivo_alinhamento = ALINHAMENTOS_DIR / (
            f"{gene1.lower()}_{gene2.lower()}_blosum62.txt"
        )
        arquivo_alinhamento.write_text(
            "\n".join(linhas_relatorio[inicio_comparacao:]) + "\n",
            encoding="utf-8"
        )

    with ARQUIVO_CSV.open("w", newline="", encoding="utf-8-sig") as arquivo:
        escritor = csv.DictWriter(
            arquivo, fieldnames=list(linhas_csv[0].keys())
        )
        escritor.writeheader()
        escritor.writerows(linhas_csv)

    linhas_relatorio.extend([
        "",
        "=" * 72,
        "VALIDACAO CONCLUIDA",
        f"CSV: {ARQUIVO_CSV}",
        f"Alinhamentos: {ALINHAMENTOS_DIR}",
    ])
    ARQUIVO_RELATORIO.write_text(
        "\n".join(linhas_relatorio) + "\n",
        encoding="utf-8"
    )

    print("\n".join(linhas_relatorio[:18]))
    print("\nArquivos gerados:")
    print(f"- {ARQUIVO_CSV}")
    print(f"- {ARQUIVO_RELATORIO}")
    print(f"- {ALINHAMENTOS_DIR}")


if __name__ == "__main__":
    main()
