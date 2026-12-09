# Projeto 01 — Genômica e Bioinformática

## Desenvolvimento de um pipeline em Python para caracterização físico-química e comparação de proteínas humanas

**Autora:** Márcia Oliveira  
**Área:** Bioinformática | Genômica | Biologia Molecular

---

## Sobre o projeto

Este projeto apresenta o desenvolvimento e a aplicação de um pipeline bioinformático em Python, utilizando principalmente a biblioteca Biopython, para recuperação, validação, caracterização físico-química e comparação de sequências proteicas humanas.

O estudo foi aplicado a três proteínas humanas codificadas pelos genes **HBB, HBA1 e VHL**, integrando procedimentos de manipulação de sequências biológicas, análise de propriedades moleculares, alinhamento de proteínas e visualização de resultados.

O projeto tem caráter introdutório, descritivo e exploratório, com análises realizadas exclusivamente *in silico* a partir de sequências de referência.

## Estado de sincronização do repositório

Esta branch, sincronizacao-resultados-finais, reúne ajustes nos scripts para alinhar o processamento aos resultados finais do manuscrito. A sincronização dos dados e dos arquivos de saída ainda depende da execução local e da conferência dos resultados.

**Pendências antes de considerar a sincronização concluída:**

- Baixar e validar o registro RefSeq VHL NM_000551.4 / NP_000542.1. Os arquivos versionados originalmente ainda correspondem a NM_000551.3.
- Regenerar resultados/perfil_molecular.csv e resultados/perfil_molecular_final.csv com os scripts atualizados.
- Executar os alinhamentos BLOSUM62 e publicar resultados/resultados_blosum62.csv, o relatório e os três arquivos individuais.
- Gerar e publicar a quinta figura, indice_instabilidade.png, junto das outras quatro.
- Conferir os arquivos gerados antes de integrar esta branch à branch principal.

Os scripts atualizados agora incluem validação da tradução da CDS, contagem dos aminoácidos selecionados, alinhamento global com BLOSUM62 e busca exploratória de padrão de sequência. A busca por TLKERCLQVV não é apresentada como comprovação de domínio, interação ou função molecular.

## Sincronização local dos dados e resultados

Na raiz do repositório, configure um e-mail para a consulta ao NCBI e execute os scripts abaixo no PowerShell:

```powershell
$env:NCBI_EMAIL = "seu_email@exemplo.com"
python scripts\00_baixar_vhl_refseq.py
python scripts\06_gerar_csv.py
python scripts\07_motivos_funcionais.py
python scripts\08_atualizar_csv.py
python scripts\09_validar_homologia.py
python scripts\10_visualizar_resultados.py
```

O script 00_baixar_vhl_refseq.py salva os arquivos GenBank e FASTA do acesso NM_000551.4 somente depois de conferir o acesso, a CDS de 642 nucleotídeos, a proteína NP_000542.1 e o comprimento proteico de 213 aminoácidos.

Após a execução, confira os arquivos gerados e o resultado de git status. Só então adicione e envie os dados, tabelas, alinhamentos e figuras para esta branch.

## Objetivos

Desenvolver um fluxo computacional capaz de:

- Recuperar sequências de referência no NCBI/RefSeq.
- Processar registros biológicos em formato GenBank.
- Identificar e extrair regiões codificadoras (CDS).
- Traduzir sequências nucleotídicas em proteínas.
- Validar as traduções em relação às anotações de referência.
- Calcular propriedades físico-químicas das proteínas.
- Realizar análises exploratórias de composição e padrões de sequência.
- Executar alinhamentos globais pareados com BLOSUM62.
- Calcular identidade e cobertura das sequências.
- Organizar resultados em arquivos CSV.
- Gerar representações gráficas dos parâmetros analisados.

## Genes e proteínas analisados

Foram utilizadas três sequências humanas de referência:

| Gene | RNA RefSeq | Proteína RefSeq | Contexto biológico |
|---|---|---|---|
| HBB | NM_000518.5 | NP_000509.1 | Subunidade beta da hemoglobina |
| HBA1 | NM_000558.5 | NP_000549.1 | Subunidade alfa 1 da hemoglobina |
| VHL | NM_000551.4 | NP_000542.1 | Proteína supressora tumoral von Hippel-Lindau |

As sequências foram obtidas a partir de registros RefSeq/GenBank disponibilizados pelo National Center for Biotechnology Information (NCBI).

## Metodologia e etapas do pipeline

O pipeline foi organizado em etapas sequenciais:

1. Recuperação dos registros de referência por meio da interface Entrez do NCBI.
2. Leitura e processamento dos registros GenBank.
3. Identificação e extração de uma CDS por gene.
4. Tradução das CDS considerando `codon_start` e `transl_table`.
5. Comparação da tradução computacional com a tradução anotada no GenBank.
6. Cálculo dos parâmetros físico-químicos.
7. Contagem de aminoácidos selecionados e busca exploratória de padrões de sequência.
8. Alinhamento global pareado das proteínas.
9. Organização dos resultados em arquivos CSV.
10. Geração de representações gráficas.

### Validação das sequências

As três traduções computacionais apresentaram concordância integral com as respectivas sequências proteicas anotadas nos registros de referência.

| Gene | Comprimento da CDS | Comprimento da proteína | Validação |
|---|---:|---:|---|
| HBB | 444 nt | 147 aa | Concordante |
| HBA1 | 429 nt | 142 aa | Concordante |
| VHL | 642 nt | 213 aa | Concordante |

### Caracterização físico-química

Foram calculados os seguintes parâmetros por meio da classe `ProteinAnalysis`, do Biopython:

- Comprimento da sequência;
- Massa molecular estimada;
- Ponto isoelétrico teórico (pI);
- Aromaticidade;
- Índice de instabilidade;
- GRAVY (*Grand Average of Hydropathicity*).

Os resultados obtidos foram:

| Parâmetro | HBB | HBA1 | VHL |
|---|---:|---:|---:|
| Comprimento (aa) | 147 | 142 | 213 |
| Massa molecular (Da) | 15.998,21 | 15.257,36 | 24.152,49 |
| Ponto isoelétrico (pI) | 6,74 | 8,72 | 4,70 |
| Aromaticidade | 0,0884 | 0,0775 | 0,0657 |
| Índice de instabilidade | 6,16 | 6,97 | 68,65 |
| GRAVY | 0,0136 | 0,0479 | −0,7765 |

Esses parâmetros são estimativas teóricas derivadas das sequências primárias e não substituem determinações experimentais das propriedades das proteínas.

### Análise exploratória de aminoácidos e padrões

Foram contabilizados resíduos selecionados nas três proteínas:

| Resíduo | HBB | HBA1 | VHL |
|---|---:|---:|---:|
| Cisteína (Cys) | 2 | 1 | 2 |
| Histidina (His) | 9 | 10 | 5 |
| Glicina (Gly) | 13 | 7 | 18 |
| Prolina (Pro) | 7 | 7 | 19 |
| Triptofano (Trp) | 2 | 1 | 3 |
| Tirosina (Tyr) | 3 | 3 | 6 |

Também foi realizada uma busca exploratória por padrão de sequência na proteína VHL, utilizando a expressão regular:

`[APST]L...C...[AILV]`

Foi identificado o segmento `TLKERCLQVV`, localizado entre as posições 157 e 166 da sequência de VHL.

A identificação corresponde à compatibilidade com o critério de busca implementado no pipeline. Não representa, isoladamente, comprovação de domínio funcional, interação molecular ou atividade biológica.

### Alinhamento global e comparação proteica

As comparações foram realizadas com a classe `PairwiseAligner`, do módulo `Bio.Align`, utilizando:

- Modo: global;
- Matriz de substituição: BLOSUM62;
- Penalidade de abertura de lacuna: −10,0;
- Penalidade de extensão de lacuna: −0,5.

Foram realizadas três comparações:

- HBB × HBA1;
- HBB × VHL;
- HBA1 × VHL.

A identidade foi calculada considerando tanto as posições pareadas, sem lacunas, quanto todas as colunas do alinhamento. A cobertura foi calculada separadamente para cada sequência, considerando a proporção de resíduos que participaram de posições pareadas em relação ao comprimento original da proteína.

**Resultados dos alinhamentos:**

| Comparação | Escore | Identidade nas posições pareadas | Identidade em todas as colunas | Cobertura 1 | Cobertura 2 |
|---|---:|---:|---:|---:|---:|
| HBB × HBA1 | 292,5 | 46,43% | 43,62% | 95,24% | 98,59% |
| HBB × VHL | 3,5 | 32,81% | 18,10% | 87,07% | 60,09% |
| HBA1 × VHL | −14,0 | 34,13% | 18,78% | 88,73% | 59,15% |

A comparação HBB × HBA1 apresentou o maior escore e elevada cobertura de ambas as sequências. Os alinhamentos envolvendo VHL apresentaram maior quantidade de colunas com lacunas e menores percentuais de identidade quando consideradas todas as colunas.

Os resultados devem ser interpretados considerando os parâmetros de alinhamento, a extensão das sequências e as métricas utilizadas. Identidade de sequência, isoladamente, não comprova homologia evolutiva ou equivalência funcional.

## Visualização dos resultados

Foram geradas cinco representações gráficas utilizando Matplotlib:

1. Comprimento das proteínas;
2. Massa molecular;
3. Ponto isoelétrico;
4. Índice de instabilidade;
5. GRAVY.

As figuras foram exportadas em formato PNG, com resolução de 300 dpi.

Arquivos gerados:

- `comprimento_proteinas.png`
- `peso_molecular.png`
- `ponto_isoeletrico.png`
- `indice_instabilidade.png`
- `gravy.png`

Os arquivos estão organizados no diretório resultados/figuras/. A quinta figura é gerada pelo script 10_visualizar_resultados.py.

## Organização dos resultados

Entre os principais arquivos produzidos pelo pipeline estão:

| Arquivo | Conteúdo |
|---|---|
| `perfil_molecular.csv` | Parâmetros físico-químicos |
| `perfil_molecular_final.csv` | Resultados complementados com anotações e análises exploratórias |
| `resultados_blosum62.csv` | Resultados comparativos finais dos alinhamentos BLOSUM62 (arquivo ainda não publicado na versão atual do repositório) |
| Arquivos individuais de alinhamento | Representações dos alinhamentos pareados (ainda não publicados na versão atual do repositório) |
| Arquivos PNG | Visualizações dos parâmetros analisados |

## Tecnologias e ferramentas

| Tecnologia | Aplicação |
|---|---|
| Python 3.13 | Linguagem de programação |
| Biopython 1.88 | Manipulação e análise de sequências biológicas |
| Matplotlib 3.11.1 | Visualização de dados |
| NumPy 2.5.1 | Dependência computacional |
| NCBI Entrez | Recuperação de registros biológicos |
| RefSeq/GenBank | Sequências de referência e anotações |
| PairwiseAligner | Alinhamento global pareado |
| BLOSUM62 | Matriz de substituição de aminoácidos |
| PowerShell | Ambiente de execução |
| Git e GitHub | Versionamento e documentação do projeto |

## Estrutura do projeto

O repositório está organizado em diretórios destinados à separação dos dados, scripts, resultados, evidências e arquivos de validação.

```text
projeto-01-genomica-bioinformatica/
│
├── data/
│   └── Registros e sequências de referência
│
├── evidencias/
│   └── Evidências das análises
│
├── resultados/
│   ├── perfil_molecular.csv
│   ├── perfil_molecular_final.csv
│   ├── resultados_blosum62.csv
│   ├── alinhamentos_blosum62/
│   └── figuras/
│
├── scripts/
│   └── Scripts de processamento e análise
│
├── validacao/
│   └── validacao_final.txt
│
├── .gitignore
├── README.md
└── requirements.txt
```

*Observação: a estrutura acima apresenta a organização geral do projeto; os nomes e subdiretórios devem corresponder aos arquivos efetivamente presentes no repositório.*

## Como reproduzir o projeto

Clone o repositório:

```bash
git clone https://github.com/marciaoliveira-bio/projeto-01-genomica-bioinformatica.git
```

Entre no diretório:

```bash
cd projeto-01-genomica-bioinformatica
```

Crie um ambiente virtual:

```bash
python -m venv .venv
```

Ative o ambiente no Windows PowerShell:

```powershell
.venv\Scripts\Activate.ps1
```

Instale as dependências:

```bash
pip install -r requirements.txt
```

Os scripts estão organizados na pasta `scripts/`. Execute-os conforme a sequência e as dependências definidas no projeto.

Para gerar as representações gráficas:

```powershell
python scripts\10_visualizar_resultados.py
```

## Reprodutibilidade e limitações

O projeto foi estruturado em scripts independentes, com organização dos dados de entrada e dos resultados intermediários e finais. Essa estrutura favorece a rastreabilidade e a reprodução do fluxo computacional.

As análises foram realizadas exclusivamente *in silico*, utilizando três proteínas humanas de referência. Os parâmetros físico-químicos são estimativas derivadas das sequências primárias, a busca por padrões é exploratória e os alinhamentos não substituem análises filogenéticas, estruturais ou funcionais específicas.

A ampliação do conjunto de sequências e a integração de ferramentas complementares poderão expandir as aplicações do pipeline.

## Competências desenvolvidas

- Programação em Python aplicada à Bioinformática;
- Recuperação de dados biológicos por meio do NCBI Entrez;
- Manipulação de arquivos GenBank e sequências biológicas;
- Identificação e extração de regiões codificadoras;
- Tradução e validação de sequências;
- Caracterização físico-química de proteínas;
- Análise exploratória de composição e padrões de sequência;
- Alinhamento global de proteínas;
- Interpretação de identidade e cobertura;
- Organização de dados em arquivos CSV;
- Visualização de dados moleculares;
- Desenvolvimento e documentação de pipelines bioinformáticos;
- Versionamento de projetos com Git e GitHub.

## Próximas etapas

Possíveis expansões deste projeto incluem:

- Ampliação do conjunto de proteínas analisadas;
- Comparações com sequências de diferentes espécies;
- Análises de conservação e evolução molecular;
- Integração com bancos de domínios e motivos proteicos;
- Análises estruturais e funcionais complementares;
- Desenvolvimento de pipelines para genômica e dados de sequenciamento de nova geração (NGS).

## Autora

**Márcia Oliveira**

Biomedicina | Genética e Biologia Molecular | Bioinformática

Projeto desenvolvido como parte da formação prática e da construção de um portfólio em Bioinformática aplicada às Ciências Biomédicas.

**Repositório:** https://github.com/marciaoliveira-bio/projeto-01-genomica-bioinformatica
