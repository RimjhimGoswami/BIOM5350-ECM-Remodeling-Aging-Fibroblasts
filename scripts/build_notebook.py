import nbformat as nbf

nb = nbf.v4.new_notebook()

cells = [
    nbf.v4.new_markdown_cell(
        "# Transcriptomic Profiling of Extracellular Matrix Remodeling in Aging Human Fibroblasts\n"
        "**Course:** BIOM/CIS/MTR 5350 — Final Project Walkthrough  \n"
        "**Dataset:** NCBI GEO Accession `GSE63577` (Marthandan et al., 2016)  \n\n"
        "### Project Overview & Cosmetic Formulation Framing\n"
        "In cosmetic science, biomimetic peptides such as **Hexapeptide-9** (Gly-Pro-Gln-Gly-Pro-Gln) are formulated into anti-aging skincare to stimulate dermal-epidermal junction (DEJ) proteins and structural collagen synthesis while mitigating age-related extracellular matrix (ECM) degradation. Because **GSE63577** compares young proliferating versus replicatively senescent human fibroblasts—and does not directly treat cells with Hexapeptide-9—this pipeline uses Hexapeptide-9 as the real-world biological framing and rationale, profiling the exact structural collagen genes (*COL1A1*, *COL3A1*, *COL4A1*, *COL17A1*) and matrix-degrading enzymes (*MMPs*) that Hexapeptide-9 is designed to target in aged skin.\n\n"
        "### Pipeline Architecture\n"
        "1. **`scripts/01_download.py`**: Retrieves raw gene counts and sample metadata from NCBI GEO (`GSE63577`).\n"
        "2. **`scripts/02_deseq2.R`**: Filters low-count transcripts and runs multi-factor differential gene expression (`~ cell_line + condition`) with Benjamini-Hochberg FDR correction in `DESeq2`.\n"
        "3. **`scripts/03_enrichment.R`**: Performs Gene Ontology (GO) Biological Process over-representation analysis using `clusterProfiler`.\n"
        "4. **`scripts/04_plots.py`**: Generates publication-grade PCA, Volcano, Pathway Enrichment, Heatmap, and Gene Co-Regulation figures."
    ),

    nbf.v4.new_markdown_cell(
        "## 1. Cohort Design & Sample Metadata\n"
        "We analyzed **30 primary human fibroblast samples** across five distinct fibroblast lines (`BJ`, `HFF`, `IMR90`, `MRC5`, and `WI38`), comparing **15 Young proliferating** samples against **15 Replicatively Senescent** samples."
    ),

    nbf.v4.new_code_cell(
        "import pandas as pd\n"
        "from IPython.display import display, Image\n\n"
        "meta = pd.read_csv('results/sample_metadata.csv')\n"
        "print(f'Total Samples: {len(meta)}')\n"
        "display(pd.crosstab(meta['cell_line'], meta['condition']))"
    ),

    nbf.v4.new_markdown_cell(
        "## 2. Differential Expression of Hexapeptide-9 Target Collagens & MMPs\n"
        "Controlling for baseline differences across fibroblast strains (`~ cell_line + condition` in `DESeq2`), we retained **19,364 expressed genes** and identified **2,078 genome-wide differentially expressed genes** ($\\text{FDR} < 0.05$, $|\\log_2\\text{FC}| > 1$; **1,422 upregulated** and **656 downregulated** in senescence). Below are the exact statistical results for our target ECM collagen, metalloproteinase, and senescence control panel:"
    ),

    nbf.v4.new_code_cell(
        "targets = pd.read_csv('results/ECM_collagen_MMP_targets.csv')\n"
        "display(targets.style.format({'baseMean': '{:.1f}', 'log2FoldChange': '{:.3f}', 'pvalue': '{:.2e}', 'padj': '{:.2e}'}))"
    ),

    nbf.v4.new_markdown_cell(
        "## 3. Functional Pathway Enrichment (GO Biological Processes)\n"
        "Gene Ontology over-representation analysis (`clusterProfiler`, $\\text{FDR} < 0.05$) shows that replicative senescence strongly suppresses DNA replication and cell-cycle progression while upregulating cell-adhesion and pro-inflammatory leukocyte chemotaxis pathways characteristic of the Senescence-Associated Secretory Phenotype (SASP)."
    ),

    nbf.v4.new_code_cell(
        "go_down = pd.read_csv('results/GO_BP_downregulated_in_aging.csv')\n"
        "go_up   = pd.read_csv('results/GO_BP_upregulated_in_aging.csv')\n\n"
        "print('Top 5 Suppressed GO Biological Processes in Senescence:')\n"
        "display(go_down[['ID', 'Description', 'GeneRatio', 'p.adjust']].head(5))\n\n"
        "print('Top 5 Upregulated GO Biological Processes in Senescence:')\n"
        "display(go_up[['ID', 'Description', 'GeneRatio', 'p.adjust']].head(5))"
    ),

    nbf.v4.new_markdown_cell(
        "## 4. Display Item of Merit & ECM Co-Regulation Visualizations\n"
        "### Figure 1: Transcriptomic Remodeling Across Fibroblast Senescence\n"
        "* **Panel A:** Principal Component Analysis (PCA) showing clear separation between Young and Senescent states along PC1 (41.2% variance).\n"
        "* **Panel B:** Volcano plot highlighting significant downregulation of *COL4A2*, *COL4A1*, *COL1A1*, and *ELN* alongside induction of *MMP3*, *MMP1*, and *CDKN1A*.\n"
        "* **Panel C:** Top enriched Gene Ontology Biological Processes among suppressed (blue) and upregulated (red) genes."
    ),

    nbf.v4.new_code_cell(
        "display(Image(filename='figures/Figure1_Display_Item_of_Merit.png', width=950))"
    ),

    nbf.v4.new_markdown_cell(
        "### Figure 2: Target Collagen & MMP Expression Heatmap and Co-Regulation Matrix\n"
        "* **Panel A:** Row-scaled Z-score expression heatmap across all 30 Young and Senescent samples.\n"
        "* **Panel B:** Pairwise Pearson correlation matrix confirming strong positive co-regulation among structural collagens (e.g., *COL4A1* vs. *COL4A2* $r = 0.98$; *COL1A1* vs. *COL1A2* $r = 0.91$) and inverse correlation with *MMP1* ($r = -0.39$ to $-0.53$) and *CDKN1A* ($r = -0.58$)."
    ),

    nbf.v4.new_code_cell(
        "display(Image(filename='figures/Figure2_ECM_Target_Heatmap_and_Coregulation.png', width=900))"
    ),

    nbf.v4.new_markdown_cell(
        "## 5. Summary of Hypothesis Verdicts & Cosmetic Implications\n"
        "* **Hypothesis 1 (Structural Collagen Depletion) — Partially Supported:** Basement-membrane collagens (*COL4A2* $\\log_2\\text{FC} = -1.21$, *COL4A1* $\\log_2\\text{FC} = -1.10$) and elastin (*ELN* $\\log_2\\text{FC} = -1.44$) decreased significantly beyond $|\\log_2\\text{FC}| > 1$ ($\\text{FDR} < 0.01$), and *COL1A1* decreased significantly ($\\log_2\\text{FC} = -0.76$, $\\text{FDR} = 3.33 \\times 10^{-5}$), whereas *COL3A1* and keratinocyte-enriched *COL17A1* showed non-significant changes in dermal fibroblasts.\n"
        "* **Hypothesis 2 (Enzymatic ECM Breakdown) — Partially Supported:** *MMP3* ($\\log_2\\text{FC} = +0.78$, $\\text{FDR} = 1.94 \\times 10^{-7}$), *MMP1* ($\\log_2\\text{FC} = +0.66$, $\\text{FDR} = 7.13 \\times 10^{-3}$), and *MMP2* ($\\log_2\\text{FC} = +0.31$, $\\text{FDR} = 0.014$) were significantly upregulated ($\\text{FDR} < 0.05$), while membrane-bound *MMP14* remained unchanged.\n"
        "* **Hypothesis 3 (Pathway & Co-Regulation Remodeling) — Supported:** Global GO enrichment confirmed cell-cycle arrest and pro-inflammatory SASP activation, while pairwise correlation analysis demonstrated strong positive co-regulation among collagens and inverse co-regulation with *MMP1*."
    )
]

nb['cells'] = cells
with open("analysis_walkthrough.ipynb", "w") as f:
    nbf.write(nb, f)

print("Notebook created! Executing cells to embed outputs and figures...")
