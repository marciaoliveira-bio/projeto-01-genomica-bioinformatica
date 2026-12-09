from Bio import Entrez, SeqIO
from pathlib import Path
import os
import io

# Informe seu e-mail antes de executar:
# PowerShell: $env:NCBI_EMAIL = "seu_email@exemplo.com"
Entrez.email = os.environ.get("NCBI_EMAIL", "")

if not Entrez.email or "@" not in Entrez.email:
    raise ValueError(
        "Defina a variavel de ambiente NCBI_EMAIL com um e-mail valido."
    )

BASE_DIR = Path(__file__).resolve().parent.parent
DATA_DIR = BASE_DIR / "data"
DATA_DIR.mkdir(parents=True, exist_ok=True)

ACCESSION = "NM_000551.4"
ARQUIVO_GB = DATA_DIR / f"VHL_{ACCESSION}.gb"
ARQUIVO_FASTA = DATA_DIR / f"VHL_{ACCESSION}.fasta"

print(f"Baixando registro RefSeq {ACCESSION} do NCBI...")

with Entrez.efetch(
    db="nuccore",
    id=ACCESSION,
    rettype="gb",
    retmode="text"
) as handle:
    genbank_text = handle.read()

registro = SeqIO.read(io.StringIO(genbank_text), "genbank")

if registro.id != ACCESSION:
    raise ValueError(
        f"Acesso retornado inesperado: {registro.id}; esperado: {ACCESSION}"
    )

cds_features = [
    feature for feature in registro.features
    if feature.type == "CDS"
]

if len(cds_features) != 1:
    raise ValueError(
        f"Esperada uma CDS; foram encontradas {len(cds_features)}."
    )

cds = cds_features[0]
protein_id = cds.qualifiers.get("protein_id", [""])[0]
translation = cds.qualifiers.get("translation", [""])[0].rstrip("*")

if protein_id != "NP_000542.1":
    raise ValueError(
        f"Proteina inesperada: {protein_id}; esperado: NP_000542.1"
    )

if len(cds.extract(registro.seq)) != 642:
    raise ValueError(
        "Comprimento da CDS diferente de 642 nt. "
        "Nao grave os arquivos sem revisar o registro."
    )

if len(translation) != 213:
    raise ValueError(
        "Comprimento da proteina diferente de 213 aa. "
        "Nao grave os arquivos sem revisar o registro."
    )

# Grava somente depois de validar acesso, CDS, proteina e comprimentos.
ARQUIVO_GB.write_text(genbank_text, encoding="utf-8")
SeqIO.write(registro, ARQUIVO_FASTA, "fasta")

print("\nVALIDACAO CONCLUIDA")
print(f"Transcrito: {registro.id}")
print(f"Comprimento do RNA: {len(registro.seq)} nt")
print(f"CDS: {len(cds.extract(registro.seq))} nt")
print(f"Proteina: {protein_id} ({len(translation)} aa)")
print(f"GenBank salvo em: {ARQUIVO_GB}")
print(f"FASTA salvo em: {ARQUIVO_FASTA}")
