import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
import seaborn as sns
from sklearn.decomposition import PCA

# 1. Load processed outputs from R
res_df  = pd.read_csv("results/DESeq2_all_genes.csv").dropna(subset=["padj", "Symbol"])
vst_df  = pd.read_csv("results/vst_normalized_counts.csv", index_col=0)
meta    = pd.read_csv("results/sample_metadata.csv")
go_down = pd.read_csv("results/GO_BP_downregulated_in_aging.csv").head(6)
go_up   = pd.read_csv("results/GO_BP_upregulated_in_aging.csv").head(6)

plt.rcParams["font.sans-serif"] = "DejaVu Sans"
plt.rcParams["axes.edgecolor"] = "#333333"
plt.rcParams["axes.linewidth"] = 0.8

# ==============================================================================
# FIGURE 1: 3-PANEL DISPLAY ITEM OF MERIT
# ==============================================================================
fig, axes = plt.subplots(1, 3, figsize=(19, 5.8), dpi=300)

# Panel A: PCA Plot
pca = PCA(n_components=2)
pcs = pca.fit_transform(vst_df.T)
pca_df = pd.DataFrame(pcs, columns=["PC1", "PC2"], index=vst_df.columns).join(meta.set_index("sample_id"))

sns.scatterplot(
    data=pca_df, x="PC1", y="PC2", hue="condition", style="cell_line",
    palette={"Young": "#2b8cbe", "Senescent": "#e34a33"}, s=95, alpha=0.9, ax=axes[0]
)
axes[0].set_title("A. Fibroblast Transcriptome PCA", fontweight="bold", fontsize=12)
axes[0].set_xlabel(f"PC1 ({pca.explained_variance_ratio_[0]*100:.1f}% variance)")
axes[0].set_ylabel(f"PC2 ({pca.explained_variance_ratio_[1]*100:.1f}% variance)")
axes[0].legend(frameon=True, fontsize=8, loc="best")

# Panel B: Volcano Plot with Non-Overlapping Callout Labels
res_df["neg_log10_padj"] = -np.log10(res_df["padj"].clip(lower=1e-300))
res_df["Status"] = "Not Significant"
res_df.loc[(res_df["padj"] < 0.05) & (res_df["log2FoldChange"] > 1), "Status"] = "Upregulated (log2FC > 1)"
res_df.loc[(res_df["padj"] < 0.05) & (res_df["log2FoldChange"] < -1), "Status"] = "Downregulated (log2FC < -1)"

palette_volc = {
    "Not Significant": "#cccccc",
    "Upregulated (log2FC > 1)": "#e34a33",
    "Downregulated (log2FC < -1)": "#2b8cbe"
}
sns.scatterplot(
    data=res_df, x="log2FoldChange", y="neg_log10_padj", hue="Status",
    palette=palette_volc, alpha=0.55, s=18, linewidth=0, ax=axes[1]
)
axes[1].axvline(1, linestyle="--", color="gray", lw=0.8)
axes[1].axvline(-1, linestyle="--", color="gray", lw=0.8)
axes[1].axhline(-np.log10(0.05), linestyle="--", color="gray", lw=0.8)

# Custom (dx, dy) offsets so labels never collide
label_offsets = {
    "COL4A2": (-2.4, 14),
    "COL4A1": (-2.6, 8),
    "COL1A1": (-2.3, 2),
    "ELN":    (-2.4, -3),
    "MMP3":   (2.3, 14),
    "CDKN1A": (2.5, 8),
    "MMP1":   (2.2, 2)
}

for gene, (dx, dy) in label_offsets.items():
    sub = res_df[res_df["Symbol"] == gene]
    if not sub.empty:
        x_val = sub["log2FoldChange"].values[0]
        y_val = sub["neg_log10_padj"].values[0]
        axes[1].scatter([x_val], [y_val], color="black", s=28, zorder=5)
        axes[1].annotate(
            gene,
            xy=(x_val, y_val),
            xytext=(x_val + dx, y_val + dy),
            fontsize=8.5, fontweight="bold", color="#111111",
            ha="center", va="center",
            arrowprops=dict(arrowstyle="-", color="#333333", lw=0.8)
        )

axes[1].set_title("B. Differential Expression (Senescent vs. Young)", fontweight="bold", fontsize=12)
axes[1].set_xlabel("Log2 Fold Change (Senescent / Young)")
axes[1].set_ylabel("-Log10 Adjusted P-Value (FDR)")
axes[1].legend(frameon=True, fontsize=8, loc="upper left")

# Panel C: Top Suppressed & Upregulated GO Pathways
go_down["Direction"] = "Suppressed in Senescence"
go_up["Direction"] = "Upregulated in Senescence"
go_comb = pd.concat([go_down.head(5), go_up.head(5)], ignore_index=True)
go_comb["neg_log10_q"] = -np.log10(go_comb["p.adjust"])
go_comb["Short_Desc"] = go_comb["Description"].str.slice(0, 42)

sns.barplot(
    data=go_comb, y="Short_Desc", x="neg_log10_q", hue="Direction",
    palette={"Suppressed in Senescence": "#2b8cbe", "Upregulated in Senescence": "#e34a33"},
    dodge=False, ax=axes[2]
)
axes[2].set_title("C. Top Enriched GO Biological Processes", fontweight="bold", fontsize=12)
axes[2].set_xlabel("-Log10 Adjusted P-Value (FDR)")
axes[2].set_ylabel("")
axes[2].tick_params(axis="y", labelsize=8)
axes[2].legend(frameon=True, fontsize=8, loc="lower right")

plt.tight_layout()
plt.savefig("figures/Figure1_Display_Item_of_Merit.png", dpi=300)
plt.close()

# ==============================================================================
# FIGURE 2: EXPRESSION HEATMAP & CO-REGULATION CORRELATION MATRIX
# ==============================================================================
targets = ["COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL4A2", "COL7A1", "ELN", "MMP1", "MMP2", "MMP3", "CDKN1A"]
sub_vst = vst_df.loc[vst_df.index.isin(targets)].copy()

meta_sorted = meta.sort_values(["condition", "cell_line"])
sub_vst = sub_vst[meta_sorted["sample_id"]]
z_scores = sub_vst.sub(sub_vst.mean(axis=1), axis=0).div(sub_vst.std(axis=1), axis=0)

fig, axes = plt.subplots(1, 2, figsize=(16, 5.5), dpi=300, gridspec_kw={"width_ratios": [1.45, 1]})

# Panel A: Sample-level Z-score Heatmap
sns.heatmap(
    z_scores, cmap="RdBu_r", center=0,
    xticklabels=meta_sorted["condition"] + "_" + meta_sorted["cell_line"],
    cbar_kws={"label": "Z-Score Expression"}, ax=axes[0]
)
axes[0].set_title("A. Collagen & MMP Expression Across Fibroblast Aging", fontweight="bold", fontsize=11)
axes[0].tick_params(axis="x", rotation=90, labelsize=7.5)

# Panel B: Gene-Gene Co-Regulation Correlation Matrix
corr_matrix = sub_vst.T.corr()
sns.heatmap(
    corr_matrix, cmap="coolwarm", vmin=-1, vmax=1, annot=True, fmt=".2f",
    annot_kws={"size": 7}, cbar_kws={"label": "Pearson r"}, ax=axes[1]
)
axes[1].set_title("B. Gene Co-Regulation Matrix (Collagen vs. MMP)", fontweight="bold", fontsize=11)

plt.tight_layout()
plt.savefig("figures/Figure2_ECM_Target_Heatmap_and_Coregulation.png", dpi=300)
plt.close()

print("ALL FIGURES UPDATED AND SAVED CLEANLY!")
