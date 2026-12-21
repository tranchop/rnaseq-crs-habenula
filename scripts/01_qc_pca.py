
"""QC e PCA - GSE330109 (habênula, estresse crônico por contenção, camundongo)."""
import pandas as pd, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
R = "../"
counts = pd.read_csv(R+"data/GSE330109_processed_raw_count.txt.gz", sep="\t", index_col=0).round().astype(int)
grp = {"N":"naive","T":"behav_test","C":"CRS"}
meta = pd.DataFrame({"sex": ["male" if s[0]=="M" else "female" for s in counts.columns],
                     "group": [grp[s[1]] for s in counts.columns]}, index=counts.columns)
meta.to_csv(R+"data/metadata.csv")
# filtro: >=10 contagens em >=4 amostras
keep = (counts >= 10).sum(axis=1) >= 4
c = counts[keep]; print("genes:", counts.shape[0], "->", c.shape[0])
# normalização log2(CPM+1) apenas para visualização
lcpm = np.log2(c / c.sum() * 1e6 + 1)
top = lcpm.loc[lcpm.var(axis=1).nlargest(2000).index]
pca = PCA(n_components=5).fit(top.T); pc = pca.transform(top.T)
ev = pca.explained_variance_ratio_*100
fig, ax = plt.subplots(1,2, figsize=(11,4.5))
cols = {"naive":"#4C78A8","behav_test":"#F58518","CRS":"#E45756"}
for ai,(i,j) in enumerate([(0,1),(2,3)]):
    for g in cols:
        for s,m in [("male","o"),("female","s")]:
            idx = (meta.group==g)&(meta.sex==s)
            ax[ai].scatter(pc[idx.values,i], pc[idx.values,j], c=cols[g], marker=m, s=60, edgecolor="k", label=f"{g}/{s}")
    ax[ai].set_xlabel(f"PC{i+1} ({ev[i]:.1f}%)"); ax[ai].set_ylabel(f"PC{j+1} ({ev[j]:.1f}%)")
ax[1].legend(fontsize=7, bbox_to_anchor=(1,1))
plt.tight_layout(); plt.savefig(R+"figures/01_pca.png", dpi=150)
# tamanho de biblioteca + correlação entre amostras
fig, ax = plt.subplots(1,2, figsize=(11,4.5))
(counts.sum()/1e6).plot.bar(ax=ax[0], color=[cols[g] for g in meta.group]); ax[0].set_ylabel("milhões de contagens")
im = ax[1].imshow(lcpm.corr(method="spearman"), vmin=0.9, vmax=1, cmap="viridis"); plt.colorbar(im, ax=ax[1], label="Spearman")
ax[1].set_xticks(range(27)); ax[1].set_xticklabels(lcpm.columns, rotation=90, fontsize=6); ax[1].set_yticks(range(27)); ax[1].set_yticklabels(lcpm.columns, fontsize=6)
plt.tight_layout(); plt.savefig(R+"figures/02_qc_libsize_corr.png", dpi=150)
print("var explicada PC1-5:", ev.round(1))
print(pd.DataFrame(pc[:,:4], index=meta.index, columns=["PC1","PC2","PC3","PC4"]).join(meta).round(1).to_string())
