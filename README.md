# Estresse crônico e transcriptoma da habênula: reanálise de RNA-seq público (GSE330109)

Reanálise de dados públicos de RNA-seq de camundongo para testar se o **estresse crônico por contenção (CRS)** altera a expressão gênica na habênula, uma região cerebral ligada à resposta ao estresse e à depressão. A análise inclui controle de qualidade, expressão diferencial, enriquecimento funcional e a identificação de um confundidor técnico no desenho experimental.

![Volcano plot](figures/03_volcano.png)

## Resumo em 30 segundos

| | |
|---|---|
| **Pergunta** | O CRS muda a expressão gênica na habênula, em comparação com controles que passaram pelo mesmo manuseio e teste comportamental? |
| **Dados** | GEO [GSE330109](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330109): 27 amostras, camundongos C57BL/6N, machos e fêmeas |
| **Métodos** | PCA, PyDESeq2 (`~ sexo + grupo`), GSEA de GO Biological Process (clusterProfiler) |
| **Resultado** | 33 genes com padj < 0,05 (16 ↑, 17 ↓). Entre os induzidos estão *Fkbp5*, *Sgk1*, *Ddit4* e *Nfkbia*, genes regulados pelo receptor de glicocorticoide. O GSEA aponta aumento de tradução mitocondrial e fosforilação oxidativa |
| **Cuidado principal** | O grupo naïve se separa dos demais em 60% da variância (provável efeito de manuseio ou lote). Por isso a comparação é CRS vs controle testado, e não CRS vs naïve |
| **Stack** | Python (pandas, scikit-learn, PyDESeq2), R (clusterProfiler, ggplot2), R Markdown, Make |

## Resultados

**1. Controle de qualidade: o grupo naïve é um confundidor.** O PC1 explica 59,7% da variância e separa as amostras naïve de todas as outras, não o estresse. Comparar CRS com naïve inflaria o número de genes "significativos". Por isso o contraste usa os controles que passaram pelo mesmo teste comportamental (BT, n = 8) contra CRS (n = 10), com sexo como covariável. A PCA usa as 27 amostras e a expressão diferencial usa as 18 amostras BT e CRS.

![PCA](figures/01_pca.png)

**2. Expressão diferencial.** Dos 16.855 genes testados, 33 têm padj < 0,05 e 105 têm padj < 0,1. Os efeitos são pequenos (|log2FC| entre 0,22 e 0,98), como esperado para uma região pequena com poucos animais por grupo.

Os induzidos incluem quatro genes regulados pelo receptor de glicocorticoide (valores abaixo). Isso é coerente com a ativação do eixo do estresse, mas é um sinal modesto, não uma prova.

| Gene | log2FC (CRS/BT) | padj |
|---|---|---|
| *Nfkbia* | 0,40 | 0,006 |
| *Ddit4* | 0,50 | 0,013 |
| *Sgk1* | 0,47 | 0,027 |
| *Fkbp5* | 0,41 | 0,032 |

![Heatmap dos 30 genes mais significativos](figures/04_heatmap_top30.png)

**3. Enriquecimento funcional (GSEA, GO BP).** 293 termos com padj < 0,1 (148 aumentados e 145 reduzidos no CRS). Os mais fortes estão aumentados: tradução mitocondrial, fosforilação oxidativa e síntese de ATP, biogênese de ribossomos e tradução sináptica. O termo reduzido mais forte é adesão célula-célula. A análise por sobre-representação (ORA) não encontrou termos com tão poucos genes significativos, por isso o GSEA é o método principal.

![GSEA](figures/05_gsea_go_bp.png)

## Limitações

- Poucos genes significativos e efeitos pequenos (n = 8 vs 10): os resultados de enriquecimento são exploratórios.
- A informação de lote não está depositada. O confundidor foi tratado excluindo o grupo naïve, o que não prova que seja lote.
- Não testei a interação sexo × estresse.
- Não fiz KEGG.
- Reanálise de dados de terceiros, sem validação experimental.

## Próximos passos

- Validação independente dos alvos de glicocorticoide com dexametasona em células A549 (GSE295999).
- Teste da interação sexo × estresse.

## Como reproduzir

```bash
conda env create -f environment.yml && conda activate rnaseq-crs-habenula
Rscript -e 'BiocManager::install(c("org.Mm.eg.db","GO.db"))'
make    # refaz as análises, as figuras e o report.md
```

## Estrutura

```
data/       contagens brutas (GEO) e metadados
scripts/    01_qc_pca.py, 02_deseq.py, 03_annotate_plots_enrich.R
results/    tabelas de expressão diferencial e GSEA
figures/    PCA, QC, volcano, heatmap, GSEA
report.Rmd  relatório completo (gera report.md)
```

Relatório completo: [report.md](report.md)

## Fonte e autoria

Dados: NCBI GEO, série GSE330109, depositada pelos autores originais. NCBI [disclaimer e copyright](https://www.ncbi.nlm.nih.gov/home/about/policies/).
Análise: Pedro Trancho.
