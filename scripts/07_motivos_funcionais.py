from Bio import SeqIO
from pathlib import Path
import re


arquivos = {
    "HBB": Path("data/HBB_NM_000518.5.gb"),
    "HBA1": Path("data/HBA1_NM_000558.5.gb"),
    "VHL": Path("data/VHL_NM_000551.4.gb")
}


# Padrão exploratório compatível com BC-box:
# [APST]-L-x3-C-x3-[AILV]
PADRAO_BC_BOX = re.compile(r"[APST]L...C...[AILV]")


def validar_traducao(feature, cds, gene):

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
            f"{gene}: tradução anotada não encontrada."
        )

    traducao = str(
        cds.translate(table=transl_table, cds=False)
    )

    traducao = traducao[codon_start - 1:].rstrip("*")

    if traducao != anotacao:
        raise ValueError(
            f"{gene}: divergência entre tradução computacional "
            "e anotação GenBank."
        )

    return anotacao


def procurar_bc_box(proteina):

    encontrados = []

    for resultado in PADRAO_BC_BOX.finditer(proteina):

        encontrados.append({
            "sequencia": resultado.group(),
            "inicio": resultado.start() + 1,
            "fim": resultado.end()
        })

    return encontrados


def procurar_histidinas(proteina):

    return [
        i + 1
        for i, aa in enumerate(proteina)
        if aa == "H"
    ]


print("=" * 70)
print("RASTREAMENTO EXPLORATÓRIO DE MOTIVOS PROTEICOS")
print("=" * 70)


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

    proteina = validar_traducao(feature, cds, gene)

    print("\n" + "=" * 70)
    print(f"GENE: {gene}")
    print("=" * 70)

    print(f"Transcrito: {registro.id}")
    print(f"Proteína: {feature.qualifiers.get('protein_id', ['Não informado'])[0]}")
    print(f"Tamanho: {len(proteina)} aa")
    print("Validação da tradução: OK")

    if gene in ("HBB", "HBA1"):

        histidinas = procurar_histidinas(proteina)

        print("\n--- ANÁLISE DE RESÍDUOS DE HISTIDINA ---")
        print(f"Quantidade: {len(histidinas)}")
        print(f"Posições: {histidinas}")

        print(
            "Interpretação: levantamento de resíduos de histidina "
            "em proteínas da família das globinas."
        )

        print(
            "Observação: a presença desses resíduos, isoladamente, "
            "não comprova ligação ao heme."
        )

    elif gene == "VHL":

        bc_box = procurar_bc_box(proteina)

        print("\n--- BUSCA EXPLORATÓRIA DE BC-BOX ---")

        if bc_box:

            for motivo in bc_box:

                print(f"Sequência: {motivo['sequencia']}")
                print(
                    f"Posição: {motivo['inicio']}-{motivo['fim']}"
                )

            print(
                "Resultado: motivo compatível com o padrão "
                "exploratório de BC-box."
            )

        else:

            print(
                "Nenhum motivo compatível com o padrão "
                "foi encontrado."
            )

        print("\n--- CONTEXTO FUNCIONAL ANOTADO ---")
        print("Proteína: supressora tumoral von Hippel-Lindau.")
        print(
            "Contexto: participação no complexo E3 ubiquitina-ligase "
            "relacionado à regulação de HIF."
        )


print("\n" + "=" * 70)
print("RASTREAMENTO CONCLUÍDO")
print("=" * 70)
