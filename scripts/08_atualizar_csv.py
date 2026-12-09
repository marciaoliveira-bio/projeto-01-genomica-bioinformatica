import csv
from pathlib import Path


arquivo_entrada = Path("resultados/perfil_molecular.csv")
arquivo_saida = Path("resultados/perfil_molecular_final.csv")


anotacoes = {
    "HBB": {
        "Functional_Annotation": (
            "Subunidade beta da hemoglobina; "
            "proteína da família das globinas"
        ),
        "Functional_Motif": "Não identificado nesta análise",
        "Motif_Position": "Não aplicável",
        "Histidine_Count": 9
    },

    "HBA1": {
        "Functional_Annotation": (
            "Subunidade alfa da hemoglobina; "
            "proteína da família das globinas"
        ),
        "Functional_Motif": "Não identificado nesta análise",
        "Motif_Position": "Não aplicável",
        "Histidine_Count": 10
    },

    "VHL": {
        "Functional_Annotation": (
            "Proteína supressora tumoral VHL; "
            "participação na regulação de HIF"
        ),
        "Functional_Motif": (
            "TLKERCLQVV - motivo compatível com padrão "
            "exploratório de BC-box"
        ),
        "Motif_Position": "157-166",
        "Histidine_Count": 5
    }
}


if not arquivo_entrada.exists():
    raise FileNotFoundError(
        f"Arquivo de entrada não encontrado: {arquivo_entrada}"
    )


with open(
    arquivo_entrada,
    "r",
    encoding="utf-8-sig",
    newline=""
) as arquivo:

    leitor = csv.DictReader(arquivo)
    dados = list(leitor)

if not dados:
    raise ValueError("O CSV de entrada está vazio.")

if "Gene" not in (leitor.fieldnames or []):
    raise ValueError(
        f"Coluna Gene não encontrada. Cabeçalho: {leitor.fieldnames}"
    )


for linha in dados:

    gene = linha["Gene"]

    if gene not in anotacoes:
        raise ValueError(
            f"Anotação não cadastrada para o gene: {gene}"
        )

    linha.update(anotacoes[gene])


novos_campos = [
    "Functional_Annotation",
    "Functional_Motif",
    "Motif_Position",
    "Histidine_Count"
]

campos = list(dados[0].keys())

for campo in novos_campos:
    if campo not in campos:
        campos.append(campo)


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
    escritor.writerows(dados)


print("=" * 65)
print("CSV FINAL GERADO COM SUCESSO")
print("=" * 65)

print(f"\nArquivo: {arquivo_saida}")
print(f"Genes registrados: {len(dados)}")

for linha in dados:

    print(f"\nGene: {linha['Gene']}")
    print(f"Transcrito: {linha['Transcript']}")
    print(f"Anotação: {linha['Functional_Annotation']}")
    print(f"Histidinas: {linha['Histidine_Count']}")
    print(f"Motivo: {linha['Functional_Motif']}")
    print(f"Posição: {linha['Motif_Position']}")
