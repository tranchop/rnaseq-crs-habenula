
"""Expressão diferencial: CRS vs controle testado (BT), ~ sex + group (PyDESeq2)."""
import pandas as pd
from pydeseq2.dds import DeseqDataSet
from pydeseq2.ds import DeseqStats
R = "../"
counts = pd.read_csv(R+"data/GSE330109_processed_raw_count.txt.gz", sep="\t", index_col=0).round().astype(int)
meta = pd.read_csv(R+"data/metadata.csv", index_col=0)
meta = meta[meta.group.isin(["behav_test","CRS"])]          # naive excluído: confundido (PC1 = 60%)
c = counts[meta.index].T
c = c.loc[:, (c >= 10).sum() >= 4]
dds = DeseqDataSet(counts=c, metadata=meta, design="~ sex + group", quiet=True)
dds.deseq2()
st = DeseqStats(dds, contrast=["group","CRS","behav_test"], quiet=True)
st.summary()
res = st.results_df.sort_values("pvalue"); res.index.name = "gene_id"
res.to_csv(R+"results/de_CRS_vs_BT.csv")
print(c.shape, meta.group.value_counts().to_dict())
print("padj<0.05:", (res.padj<0.05).sum(), "| up:", ((res.padj<0.05)&(res.log2FoldChange>0)).sum(), "| down:", ((res.padj<0.05)&(res.log2FoldChange<0)).sum())
print("padj<0.1:", (res.padj<0.1).sum())
print(res.head(10).round(4).to_string())
