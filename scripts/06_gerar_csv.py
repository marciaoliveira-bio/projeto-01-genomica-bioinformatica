from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
from pathlib import Path
import csv

# ============================================================
# CAMINHOS E REGISTROS DE REFERENCIA
# ============================================================

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
RESULTADOS_DIR = BASE_DIR / "resultados"
RESULTADOS_DIR.mkdir(parents=True, exist_ok=True)

ARQUIVO_SAIDA = RESULTADOS_DIR / "perfil_molecular.csv"

ARQUIVOS = {
    "HBB": DATA_DIR / "HBB_NM_000518.5.gb",
    "HBA1": DATA_DIR / "HBA1_NM_000558.5.gb",
    "VHL": DATA_DIR / "VHL_NM_000551.4.gb",
}

AMINOACIDOS = {
    "Cys": "C",
    "His": "H",
    "Gly": "G",
    "Pro": "P",
    "Trp": "W",
    "Tyr": "Y",
}


# ============================================================
# EXTRAIR CDS E VALIDAR TRADUCAO
# ============================================================

def extrair_proteina(arquivo):
    registro = SeqIO.read(arquivo, "genbank")

    cds_features = [
        feature for feature in registro.features
        if feature.type == "CDS"
    ]

    if len(cds_features) != 1:
        raise ValueError(
            f"{arquivo.name}: esperada uma CDS; "
            f"encontradas {len(cds_features)}."
        )

    feature = cds_features[0]
    cds = feature.extract(registro.seq)

    codon_start = int(feature.qualifiers.get("codon_start", ["1"])[0])
    transl_table = int(feature.qualifiers.get("transl_table", ["1"])[0])

    cds_para_traducao = cds[codon_start - 1:]
    traducao_calculada = str(
        cds_para_traducao.translate(table=transl_table, cds=True)
    )

    traducao_anotada = feature.qualifiers.get("translation", [""])[0].rstrip("*")

    if not traducao_anotada:
        raise ValueError(
            f"{arquivo.name}: o registro nao contem traducao anotada."
        )

    if traducao_calculada != traducao_anotada:
        raise ValueError(
            f"{arquivo.name}: traducao calculada difere da traducao anotada."
        )

    protein_id = feature.qualifiers.get("protein_id", ["Nao informado"])[0]
    produto = feature.qualifiers.get("product", ["Nao informado"])[0]

    return {
        "registro": registro,
        "feature": feature,
        "cds": cds,
        "proteina": traducao_anotada,
        "protein_id": protein_id,
        "produto": produto,
    }


# ============================================================
# CALCULAR PARAMETROS E CONTAGENS
# ============================================================

def analisar_gene(gene, arquivo):
    dados = extrair_proteina(arquivo)
    proteina = dados["proteina"]
    analise = ProteinAnalysis(proteina)

    linha = {
        "Gene": gene,
        "Transcript": dados["registro"].id,
        "Protein_ID": dados["protein_id"],
        "Produto": dados["produto"],
        "CDS_nt": len(dados["cds"]),
        "RNA_nt": len(dados["cds"]),
        "Protein_aa": len(proteina),
        "Molecular_Weight_Da": round(analise.molecular_weight(), 2),
        "pI": round(analise.isoelectric_point(), 2),
        "Aromaticity": round(analise.aromaticity(), 4),
        "Instability_Index": round(analise.instability_index(), 2),
        "GRAVY": round(analise.gravy(), 4),
    }

    for nome, aminoacido in AMINOACIDOS.items():
        linha[nome] = proteina.count(aminoacido)

    return linha


def main():
    resultados = []

    for gene, arquivo in ARQUIVOS.items():
        if not arquivo.exists():
            raise FileNotFoundError(
                f"Arquivo nao encontrado: {arquivo}. "
                "Execute primeiro scripts/00_baixar_vhl_refseq.py "
                "para obter o registro VHL NM_000551.4."
            )

        resultados.append(analisar_gene(gene, arquivo))

    campos = list(resultados[0].keys())

    with ARQUIVO_SAIDA.open(
        "w",
        newline="",
        encoding="utf-8-sig"
    ) as arquivo:
        escritor = csv.DictWriter(arquivo, fieldnames=campos)
        escritor.writeheader()
        escritor.writerows(resultados)

    print("=" * 68)
    print("PERFIL MOLECULAR GERADO E VALIDADO")
    print("=" * 68)

    for linha in resultados:
        print(
            f"{linha['Gene']} | {linha['Transcript']} | "
            f"{linha['Protein_ID']} | {linha['Protein_aa']} aa | "
            f"CDS: {linha['CDS_nt']} nt"
        )

    print(f"\nArquivo salvo em: {ARQUIVO_SAIDA}")


if __name__ == "__main__":
    main()
