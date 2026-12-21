RNA-seq da habênula sob estresse crônico por contenção (GSE330109)
================

- [Dados e desenho](#dados-e-desenho)
- [1. Controle de qualidade e PCA](#1-controle-de-qualidade-e-pca)
- [2. Expressão diferencial (PyDESeq2,
  `~ sex + group`)](#2-expressão-diferencial-pydeseq2--sex--group)
- [3. Enriquecimento funcional (GSEA, GO Biological
  Process)](#3-enriquecimento-funcional-gsea-go-biological-process)
- [Limitações](#limitações)
- [Reprodutibilidade](#reprodutibilidade)

**Pergunta.** O estresse crônico por contenção (CRS) altera a expressão
gênica na habênula de camundongos em relação a controles que passaram
pelo mesmo manuseio e teste comportamental, e quais processos biológicos
são afetados?

**Achado principal.** Entre os genes induzidos pelo CRS estão alvos do
receptor de glicocorticoide (*Fkbp5*, *Sgk1*, *Ddit4*, *Nfkbia*), e o
GSEA aponta aumento de tradução mitocondrial e fosforilação oxidativa. O
efeito por gene é pequeno. O grupo naïve se separa dos demais (provável
efeito de manuseio ou lote) e foi excluído da comparação.

## Dados e desenho

Dados públicos do GEO
([GSE330109](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330109)):
27 amostras de habênula de camundongos C57BL/6N, machos e fêmeas.

| Grupo      | Sexo   |   n |
|:-----------|:-------|----:|
| behav_test | female |   4 |
| CRS        | female |   5 |
| naive      | female |   4 |
| behav_test | male   |   4 |
| CRS        | male   |   5 |
| naive      | male   |   5 |

## 1. Controle de qualidade e PCA

<figure>
<img src="figures/01_pca.png" alt="PCA" />
<figcaption aria-hidden="true">PCA</figcaption>
</figure>

O PC1 explica 59,7% da variância e separa as amostras **naïve** de todas
as outras. Isso sugere manuseio, teste comportamental ou lote, e não
estresse. Por isso a comparação é **CRS vs controle testado (BT)**.
Comparar CRS com naïve geraria milhares de falsos positivos.

<figure>
<img src="figures/02_qc_libsize_corr.png"
alt="Tamanho de biblioteca e correlação" />
<figcaption aria-hidden="true">Tamanho de biblioteca e
correlação</figcaption>
</figure>

## 2. Expressão diferencial (PyDESeq2, `~ sex + group`)

    ## Genes testados: 16855 | padj < 0,05: 33 (16 up, 17 down) | padj < 0,1: 105

<figure>
<img src="figures/03_volcano.png" alt="Volcano" />
<figcaption aria-hidden="true">Volcano</figcaption>
</figure>

| Gene               | log2FC (CRS/BT) |   padj |
|:-------------------|----------------:|-------:|
| Ugt8a              |           -0.47 | 0.0001 |
| Trib1              |            0.52 | 0.0001 |
| Rhou               |            0.33 | 0.0046 |
| Nfkbia             |            0.40 | 0.0055 |
| Net1               |            0.38 | 0.0062 |
| Kif16b             |           -0.34 | 0.0122 |
| Ermn               |           -0.32 | 0.0134 |
| Ddit4              |            0.50 | 0.0134 |
| ENSMUSG00000104277 |           -0.83 | 0.0143 |
| Sgk1               |            0.47 | 0.0274 |
| Sox2ot             |           -0.34 | 0.0320 |
| Fkbp5              |            0.41 | 0.0320 |
| Fam20a             |            0.40 | 0.0331 |
| Lcp1               |           -0.43 | 0.0331 |
| Abcc12             |           -0.75 | 0.0331 |

<figure>
<img src="figures/04_heatmap_top30.png"
alt="Heatmap dos 30 genes mais significativos" />
<figcaption aria-hidden="true">Heatmap dos 30 genes mais
significativos</figcaption>
</figure>

## 3. Enriquecimento funcional (GSEA, GO Biological Process)

| Termo GO                                                  |   NES |    padj |
|:----------------------------------------------------------|------:|--------:|
| mitochondrial translation                                 |  2.51 | 0.0e+00 |
| mitochondrial gene expression                             |  2.31 | 3.0e-08 |
| nucleoside triphosphate biosynthetic process              |  2.38 | 2.5e-07 |
| cytoplasmic translation                                   |  2.17 | 2.6e-07 |
| purine ribonucleoside triphosphate biosynthetic process   |  2.39 | 3.4e-07 |
| ribonucleoside triphosphate biosynthetic process          |  2.39 | 3.7e-07 |
| translation at presynapse                                 |  2.59 | 5.0e-07 |
| translation at synapse                                    |  2.55 | 5.0e-07 |
| translation at postsynapse                                |  2.55 | 5.0e-07 |
| cell-cell adhesion via plasma-membrane adhesion molecules | -2.09 | 5.0e-07 |
| purine nucleoside triphosphate biosynthetic process       |  2.38 | 5.5e-07 |
| ribosome biogenesis                                       |  1.98 | 8.1e-07 |

<figure>
<img src="figures/05_gsea_go_bp.png" alt="GSEA" />
<figcaption aria-hidden="true">GSEA</figcaption>
</figure>

Os termos mais fortes estão aumentados no CRS: tradução mitocondrial,
fosforilação oxidativa e síntese de ATP, biogênese de ribossomos e
tradução sináptica. A análise por sobre-representação (ORA) com padj \<
0,1 não achou termos, o que é esperado com poucos genes significativos.
Por isso o GSEA é o método principal.

## Limitações

- Poucos genes significativos e efeitos pequenos (n = 8 vs 10): o
  enriquecimento é exploratório.
- Interação sexo × estresse não testada.
- Lote não está depositado. O confundidor foi tratado excluindo o grupo
  naïve, o que não prova que seja lote.
- KEGG não foi feito.

## Reprodutibilidade

    ## R version 4.5.3 (2026-03-11)

    ## clusterProfiler 4.18.4 
    ## org.Mm.eg.db 3.22.0 
    ## GO.db 3.22.0 
    ## ggplot2 4.0.3 
    ## ggrepel 0.9.8 
    ## pheatmap 1.0.13 
    ## knitr 1.52 
    ## rmarkdown 2.32
