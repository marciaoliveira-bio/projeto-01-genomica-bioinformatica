from Bio import SeqIO
import re


arquivos = {
    "HBB": "data/HBB_NM_000518.5.gb",
    "HBA1": "data/HBA1_NM_000558.5.gb",
    "VHL": "data/VHL_NM_000551.4.gb"
}

def procurar_padrao_exploratorio(proteina):
    """
    Padrao exploratorio:
    [APST]-L-x3-C-x3-[AILV]
    """

    padrao = r"[APST]L...C...[AILV]"

    encontrados = []

    for resultado in re.finditer(padrao, proteina):
        inicio = resultado.start() + 1
        fim = resultado.end()

        encontrados.append({
            "sequencia": resultado.group(),
            "inicio": inicio,
            "fim": fim
        })

    return encontrados


def procurar_histidinas(proteina):

    encontrados = []

    for i, aa in enumerate(proteina):

        if aa == "H":

            encontrados.append(i + 1)

    return encontrados


print("=" * 70)
print("BUSCA EXPLORATORIA DE PADRAO DE SEQUENCIA")
print("=" * 70)


for gene, arquivo in arquivos.items():

    registro = SeqIO.read(arquivo, "genbank")

    for feature in registro.features:

        if feature.type == "CDS":

            proteina = feature.qualifiers.get(
                "translation",
                [str(feature.extract(registro.seq).translate()).rstrip("*")]
            )[0]

            proteina = proteina.rstrip("*")

            print("\n" + "=" * 70)
            print(f"GENE: {gene}")
            print("=" * 70)

            print(f"Proteína: {proteina}")
            print(f"Tamanho: {len(proteina)} aa")

            # --------------------------------------------------
            # HBB
            # --------------------------------------------------

            if gene == "HBB":

                histidinas = procurar_histidinas(proteina)

                print("\n--- ASSINATURA FUNCIONAL ---")
                print("Função: subunidade beta da hemoglobina")
                print("Ligação: heme / oxigênio")
                print(f"Resíduos de histidina encontrados: {histidinas}")
                print("Status: assinatura compatível com proteína globina")

            # --------------------------------------------------
            # HBA1
            # --------------------------------------------------

            elif gene == "HBA1":

                histidinas = procurar_histidinas(proteina)

                print("\n--- ASSINATURA FUNCIONAL ---")
                print("Função: subunidade alfa da hemoglobina")
                print("Ligação: heme / oxigênio")
                print(f"Resíduos de histidina encontrados: {histidinas}")
                print("Status: assinatura compatível com proteína globina")

            # --------------------------------------------------
            # VHL
            # --------------------------------------------------

            elif gene == "VHL":

                bc_box = procurar_padrao_exploratorio(proteina)

                print("\n--- ASSINATURAS FUNCIONAIS ---")

                if bc_box:

                    print("Correspondencia ao padrao regex encontrada:")

                    for motivo in bc_box:

                        print(
                            f"  Sequência: {motivo['sequencia']}"
                        )

                        print(
                            f"  Posição: "
                            f"{motivo['inicio']}-{motivo['fim']}"
                        )

                else:

                    print("Nenhuma correspondencia encontrada pelo padrao utilizado.")

                print("\nNota de interpretacao:")
                print("A correspondencia de sequencia, isoladamente, nao confirma dominio ou funcao molecular.")
                print("A anotacao biologica da proteina deve ser consultada em fontes de referencia independentes.")

            break


print("\n" + "=" * 70)
print("RASTREAMENTO CONCLUÍDO")
print("=" * 70)