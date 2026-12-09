from Bio import SeqIO
from Bio.SeqUtils.ProtParam import ProteinAnalysis
import csv
from pathlib import Path


arquivos = {
    "HBB": Path("data/HBB_NM_000518.5.gb"),
    "HBA1": Path("data/HBA1_NM_000558.5.gb"),
    "VHL": Path("data/VHL_NM_000551.4.gb")
}

arquivo_saida = Path("resultados/perfil_molecular.csv")
arquivo_saida.parent.mkdir(parents=True, exist_ok=True)

campos = [
    "Gene",
    "Transcript",
    "Protein_ID",
    "Produto",
    "CDS_nt",
    "Protein_aa",
    "Molecular_Weight_Da",
    "pI",
    "Aromaticity",
    "Instability_Index",
    "GRAVY",
    "Cys",
    "His",
    "Gly",
    "Pro",
    "Trp",
    "Tyr"
]

resultados = []

for gene, caminho in arquivos.items():

    registro = SeqIO.read(caminho, "genbank")

    cds_features = [
        feature for feature in registro.features
        if feature.type == "CDS"
    ]

    if len(cds_features) != 1:
        raise ValueError(
            f"{gene}: esperado exatamente 1 CDS; "
            f"encontradas {len(cds_features)}."
        )

    feature = cds_features[0]
    cds = feature.extract(registro.seq)

    codon_start = int(
        feature.qualifiers.get("codon_start", ["1"])[0]
    )

    transl_table = int(
        feature.qualifiers.get("transl_table", ["1"])[0]
    )

    anotacao = feature.qualifiers.get("translation", [""])[0]
    anotacao = anotacao.rstrip("*")

    if not anotacao:
        raise ValueError(
            f"{gene}: tradução anotada não encontrada no GenBank."
        )

    traducao = str(
        cds.translate(
            table=transl_table,
            cds=False
        )
    )

    traducao = traducao[codon_start - 1:].rstrip("*")

    if traducao != anotacao:
        raise ValueError(
            f"{gene}: a tradução computacional não corresponde "
            "à tradução anotada no GenBank."
        )

    proteina = anotacao
    analise = ProteinAnalysis(proteina)

    protein_id = feature.qualifiers.get(
        "protein_id", ["Não informado"]
    )[0]

    produto = feature.qualifiers.get(
        "product", ["Não informado"]
    )[0]

    resultados.append({
        "Gene": gene,
        "Transcript": registro.id,
        "Protein_ID": protein_id,
        "Produto": produto,
        "CDS_nt": len(cds),
        "Protein_aa": len(proteina),
        "Molecular_Weight_Da": round(
            analise.molecular_weight(), 2
        ),
        "pI": round(
            analise.isoelectric_point(), 2
        ),
        "Aromaticity": round(
            analise.aromaticity(), 4
        ),
        "Instability_Index": round(
            analise.instability_index(), 2
        ),
        "GRAVY": round(
            analise.gravy(), 4
        ),
        "Cys": proteina.count("C"),
        "His": proteina.count("H"),
        "Gly": proteina.count("G"),
        "Pro": proteina.count("P"),
        "Trp": proteina.count("W"),
        "Tyr": proteina.count("Y")
    })

    print(
        f"{gene} | {registro.id} | "
        f"{protein_id} | {len(proteina)} aa | "
        "Validação da tradução: OK"
    )


with open(
    arquivo_saida,
    "w",
    newline="",
    encoding="utf-8-sig"
) as arquivo:

    escritor = csv.DictWriter(
        arquivo,
        fieldnames=campos
    )

    escritor.writeheader()
    escritor.writerows(resultados)


print("\n" + "=" * 60)
print("CSV GERADO COM SUCESSO")
print("=" * 60)

print(f"\nArquivo: {arquivo_saida}")
print(f"Número de genes analisados: {len(resultados)}")

for resultado in resultados:
    print(
        f"- {resultado['Gene']}: "
        f"{resultado['Protein_aa']} aa"
    )
