# Anotação, volcano, heatmap e enriquecimento (GO BP) - GSE330109, CRS vs BT
suppressPackageStartupMessages({
  library(ggplot2); library(ggrepel); library(pheatmap)
  library(clusterProfiler); library(org.Mm.eg.db)
})
R <- "../"
res <- read.csv(paste0(R, "results/de_CRS_vs_BT.csv"), check.names = FALSE)
res$ensembl <- sub("\\..*$", "", res$gene_id)
res$symbol  <- mapIds(org.Mm.eg.db, res$ensembl, "SYMBOL", "ENSEMBL", multiVals = "first")
res$symbol[is.na(res$symbol)] <- res$ensembl[is.na(res$symbol)]
write.csv(res, paste0(R, "results/de_CRS_vs_BT_annotated.csv"), row.names = FALSE)
res <- res[!is.na(res$padj), ]

# ---- Volcano
res$sig <- ifelse(res$padj < 0.05, ifelse(res$log2FoldChange > 0, "Up (CRS)", "Down (CRS)"), "n.s.")
lab <- head(res[res$padj < 0.05, ][order(res$padj[res$padj < 0.05]), ], 15)
p <- ggplot(res, aes(log2FoldChange, -log10(padj), colour = sig)) +
  geom_point(size = 1, alpha = .6) +
  scale_colour_manual(values = c("Up (CRS)" = "#E45756", "Down (CRS)" = "#4C78A8", "n.s." = "grey70")) +
  geom_hline(yintercept = -log10(0.05), linetype = 2, colour = "grey40") +
  geom_text_repel(data = lab, aes(label = symbol), size = 3, colour = "black", max.overlaps = 30) +
  labs(title = "Habênula: CRS vs controle testado (BT)", x = "log2 fold change", y = "-log10(padj)", colour = NULL) +
  theme_bw()
ggsave(paste0(R, "figures/03_volcano.png"), p, width = 7, height = 5.5, dpi = 150)

# ---- Heatmap (top 30 por padj), log2 CPM em z-score por gene
counts <- read.delim(paste0(R, "data/GSE330109_processed_raw_count.txt.gz"), row.names = 1, check.names = FALSE)
meta <- read.csv(paste0(R, "data/metadata.csv"), row.names = 1)
meta <- meta[meta$group %in% c("behav_test", "CRS"), ]
meta <- meta[order(meta$group, meta$sex), ]
cpm <- log2(sweep(as.matrix(counts[, rownames(meta)]), 2, colSums(counts[, rownames(meta)]), "/") * 1e6 + 1)
top <- head(res[order(res$padj), ], 30)
m <- cpm[top$gene_id, ]; rownames(m) <- make.unique(top$symbol)
png(paste0(R, "figures/04_heatmap_top30.png"), width = 1100, height = 900, res = 130)
pheatmap(m, scale = "row", annotation_col = meta, cluster_cols = FALSE,
         color = colorRampPalette(c("#4C78A8", "white", "#E45756"))(100),
         main = "Top 30 genes (padj) - CRS vs BT")
dev.off()

# ---- Enriquecimento: GSEA GO BP no ranking por estatística de Wald (todos os genes testados)
ranks <- res$stat; names(ranks) <- res$ensembl
ranks <- sort(ranks[!duplicated(names(ranks))], decreasing = TRUE)
set.seed(1)
gs <- gseGO(ranks, OrgDb = org.Mm.eg.db, keyType = "ENSEMBL", ont = "BP",
            minGSSize = 15, maxGSSize = 500, pvalueCutoff = 0.1, eps = 0, seed = TRUE, verbose = FALSE)
gsr <- as.data.frame(gs)
write.csv(gsr, paste0(R, "results/gsea_GO_BP.csv"), row.names = FALSE)
cat("GSEA termos (padj<0.1):", nrow(gsr), "\n")
if (nrow(gsr) > 0) {
  top_t <- head(gsr[order(gsr$p.adjust), ], 20)
  top_t$Description <- factor(top_t$Description, levels = rev(top_t$Description))
  q <- ggplot(top_t, aes(NES, Description, fill = NES > 0)) + geom_col() +
    scale_fill_manual(values = c("TRUE" = "#E45756", "FALSE" = "#4C78A8"), guide = "none") +
    labs(title = "GSEA GO Biological Process (top 20)", x = "NES", y = NULL) + theme_bw()
  ggsave(paste0(R, "figures/05_gsea_go_bp.png"), q, width = 9, height = 6, dpi = 150)
}

# ---- ORA GO BP com genes padj<0.1 (universo = genes testados)
sig <- res$ensembl[res$padj < 0.1]
ego <- enrichGO(sig, OrgDb = org.Mm.eg.db, keyType = "ENSEMBL", ont = "BP", universe = unique(res$ensembl),
                pAdjustMethod = "BH", pvalueCutoff = 0.1, readable = TRUE)
write.csv(as.data.frame(ego), paste0(R, "results/ora_GO_BP.csv"), row.names = FALSE)
cat("ORA termos:", nrow(as.data.frame(ego)), "\n")
print(head(res[order(res$padj), c("symbol", "log2FoldChange", "padj")], 15))
print(head(gsr[order(gsr$p.adjust), c("Description", "NES", "p.adjust")], 15))
