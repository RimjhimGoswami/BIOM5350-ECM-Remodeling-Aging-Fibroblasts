# Transcriptomic Profiling of Extracellular Matrix Remodeling in Aging Human Fibroblasts

**Author:** Rimjhim Goswami  
**Course:** BIOM/CIS/MTR 5350 — Final Project  
**Dataset:** NCBI GEO Accession [`GSE63577`](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE63577) (Marthandan et al., 2016)

---

## 1. Project Overview & Scientific Rationale
In cosmetic science, biomimetic peptides such as **Hexapeptide-9** (Gly-Pro-Gln-Gly-Pro-Gln) are formulated into topical anti-aging skincare to reinforce dermal-epidermal junction (DEJ) proteins and structural collagens while mitigating age-related extracellular matrix (ECM) degradation. Because **GSE63577** profiles untreated young proliferating versus replicatively senescent human fibroblasts—and does not directly treat cells with Hexapeptide-9—this pipeline uses Hexapeptide-9 as the real-world biological framing and rationale, quantifying baseline transcriptional shifts across the exact structural collagens (*COL1A1*, *COL1A2*, *COL3A1*, *COL4A1*, *COL4A2*, *COL7A1*, *COL17A1*), elastin (*ELN*), and matrix metalloproteinases (*MMP1*, *MMP2*, *MMP3*, *MMP9*, *MMP14*) targeted in aged human dermis.

---

## 2. Repository Structure
```text
├── README.md                                           # Project documentation, data provenance, and reproduction guide
├── run_all.sh                                          # Master end-to-end sequential execution script
├── .gitignore                                          # Excludes raw downloaded archives (data/) from version control
├── analysis_walkthrough.ipynb                          # Self-contained Jupyter Notebook displaying tables & figures inline
├── BIOM5350_Final_Project_Writeup.pdf                  # Complete project write-up, figures, and Appendix A
├── scripts/
│   ├── 01_download.py                                  # Programmatically retrieves GSE63577 counts & metadata from NCBI FTP
│   ├── 02_deseq2.R                                     # Filters low counts & runs DESeq2 (~ cell_line + condition, FDR < 0.05)
│   ├── 03_enrichment.R                                 # Runs clusterProfiler GO Biological Process enrichment
│   ├── 04_plots.py                                     # Generates 300-DPI Figure 1 (Display Item of Merit) & Figure 2
│   └── build_notebook.py                               # Compiles summary tables and figures into analysis_walkthrough.ipynb
├── results/
│   ├── sample_metadata.csv                             # Cohort mapping (30 samples: 15 Young vs. 15 Senescent across 5 lines)
│   ├── DESeq2_all_genes.csv                            # Full genome-wide differential expression results (19,364 genes)
│   ├── ECM_collagen_MMP_targets.csv                    # Exact DESeq2 statistics for target collagens, MMPs, & senescence controls
│   ├── vst_normalized_counts.csv                       # Variance-stabilized expression matrix used for PCA & heatmaps
│   ├── GO_BP_downregulated_in_aging.csv                # Enriched GO Biological Processes among downregulated DEGs
│   └── GO_BP_upregulated_in_aging.csv                  # Enriched GO Biological Processes among upregulated DEGs
├── figures/
│   ├── Figure1_Display_Item_of_Merit.png               # 3-panel summary: PCA (A), Volcano plot (B), & GO enrichment (C)
│   └── Figure2_ECM_Target_Heatmap_and_Coregulation.png # Z-score expression heatmap (A) & Pearson correlation matrix (B)
└── docs_AI_Implementation/
    ├── BIOM5350_AI_Implementation_Plan.pdf             # Analytic Implementation Plan & Human+AI Governance
    └── BIOM5350_Prompt_Output_Log.pdf                  # Complete AI Prompt & Output Log
```

---

## 3. Data Provenance & Cohort Design
* **Source:** Publicly available RNA-seq dataset **GSE63577** hosted on the NCBI Gene Expression Omnibus (GEO) FTP server (`ftp://ftp.ncbi.nlm.nih.gov/geo/series/GSE63nnn/GSE63577/`).
* **Cohort Design:** **30 primary human fibroblast endpoint samples** across five distinct fibroblast strains (`BJ`, `HFF`, `IMR90`, `MRC5`, and `WI38`), balanced across **15 Young proliferating** samples and **15 Replicatively Senescent** samples (3 biological replicates per strain per condition).
* **Storage Note:** Raw count workbooks (`data/`) are excluded from Git version control via `.gitignore` and are downloaded automatically when running `scripts/01_download.py`.

---

## 4. Software Requirements
* **Python (>= 3.9):** `pandas`, `numpy`, `matplotlib`, `seaborn`, `scikit-learn`, `nbformat`
* **R (>= 4.2):** `DESeq2`, `clusterProfiler`, `org.Hs.eg.db`, `tidyverse`, `readxl`

---

## 5. Step-by-Step Reproduction Instructions
Clone the repository and execute the pipeline sequentially from start to finish:

```bash
# 1. Clone this repository
git clone https://github.com/RimjhimGoswami/BIOM5350-ECM-Remodeling-Aging-Fibroblasts.git
cd BIOM5350-ECM-Remodeling-Aging-Fibroblasts

# 2. Option A: Run the entire pipeline end-to-end with one command
bash run_all.sh

# 2. Option B: Execute each step individually in sequence
python3 scripts/01_download.py   # Downloads & unzips GSE63577 counts + series matrix into data/
Rscript scripts/02_deseq2.R      # Runs multi-factor DESeq2 & exports CSV tables to results/
Rscript scripts/03_enrichment.R  # Runs GO Biological Process enrichment & exports CSVs to results/
python3 scripts/04_plots.py      # Reproduces Figure1_Display_Item_of_Merit.png & Figure2 in figures/
```

### Reproducing the Display Item of Merit
* Running `python3 scripts/04_plots.py` directly reproduces **`figures/Figure1_Display_Item_of_Merit.png`** (300 DPI, 3-panel summary figure presented in Section 4 of the final write-up) and **`figures/Figure2_ECM_Target_Heatmap_and_Coregulation.png`**.
* Open **`analysis_walkthrough.ipynb`** directly on GitHub or in Jupyter to inspect all pre-rendered tables, statistical outputs, and inline figures without re-running code.

---

## 6. AI Usage Disclosure
In accordance with BIOM/CIS/MTR 5350 guidelines, all scientific hypotheses, dataset selection (`GSE63577`), statistical modeling choices, and biological interpretations were conceived and verified by the author. AI assistance (Google Gemini) was used for boilerplate code generation, debugging, plot layout refinement, and repository documentation formatting (detailed in `docs_AI_Implementation/`).
