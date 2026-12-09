library(readxl)
library(DESeq2)
library(tidyverse)

# 1. Load the "counts" sheet from File 1 (contains Young vs. Senescent endpoints across all 5 fibroblast lines)
raw_df <- read_excel("data/GSE63577_counts_rpkm_exvivo_jenage_data.xls", sheet = "counts")

# Keep unique gene symbols (collapse duplicates by summing counts if any exist)
gene_annot <- raw_df %>%
  select(ensembl_gene_id, external_gene_id, description, gene_biotype) %>%
  filter(!is.na(external_gene_id) & external_gene_id != "") %>%
  distinct(external_gene_id, .keep_all = TRUE)

count_mat <- raw_df %>%
  filter(!is.na(external_gene_id) & external_gene_id != "") %>%
  group_by(external_gene_id) %>%
  summarise(across(where(is.numeric), sum)) %>%
  column_to_rownames("external_gene_id")

# 2. Build sample metadata table for all 30 samples (15 Young vs. 15 Senescent across 5 strains)
sample_names <- colnames(count_mat)
coldata <- data.frame(sample_id = sample_names, stringsAsFactors = FALSE) %>%
  mutate(
    condition = ifelse(grepl("_OLD_|_O[1-3]$|_PD7[24]_", sample_id), "Senescent", "Young"),
    cell_line = case_when(
      grepl("^BJ_", sample_id)    ~ "BJ",
      grepl("^IMR90_", sample_id) ~ "IMR90",
      grepl("^WI_38_", sample_id) ~ "WI38",
      grepl("^HFF_", sample_id)   ~ "HFF",
      grepl("^MRC_5_", sample_id) ~ "MRC5"
    )
  )

rownames(coldata) <- coldata$sample_id
coldata$condition <- factor(coldata$condition, levels = c("Young", "Senescent"))
coldata$cell_line <- factor(coldata$cell_line)
write.csv(coldata, "results/sample_metadata.csv", row.names = FALSE)

print("Sample breakdown (Condition x Cell Line):")
print(table(coldata$cell_line, coldata$condition))

# 3. Create DESeqDataSet controlling for baseline differences across cell lines
dds <- DESeqDataSetFromMatrix(
  countData = round(as.matrix(count_mat)),
  colData = coldata,
  design = ~ cell_line + condition
)

# Pre-filter low-count genes (at least 10 reads across >= 6 samples)
keep <- rowSums(counts(dds) >= 10) >= 6
dds <- dds[keep, ]
print(paste("Genes retained after filtering:", nrow(dds)))

# 4. Run DESeq2 & Variance Stabilizing Transformation (VST)
dds <- DESeq(dds)
vsd <- vst(dds, blind = FALSE)
write.csv(assay(vsd), "results/vst_normalized_counts.csv")

# 5. Extract genome-wide differential expression results (Senescent vs. Young)
res <- results(dds, contrast = c("condition", "Senescent", "Young"), alpha = 0.05)
res_df <- as.data.frame(res) %>%
  rownames_to_column("Symbol") %>%
  left_join(gene_annot, by = c("Symbol" = "external_gene_id")) %>%
  arrange(padj)

write.csv(res_df, "results/DESeq2_all_genes.csv", row.names = FALSE)

# Summary counts of significantly regulated genes (FDR < 0.05 & |log2FC| > 1)
up_count   <- sum(res_df$padj < 0.05 & res_df$log2FoldChange > 1, na.rm = TRUE)
down_count <- sum(res_df$padj < 0.05 & res_df$log2FoldChange < -1, na.rm = TRUE)
print(paste("Upregulated DEGs (FDR < 0.05, log2FC > 1):", up_count))
print(paste("Downregulated DEGs (FDR < 0.05, log2FC < -1):", down_count))

# 6. Extract specific ECM Collagen, MMP, and Senescence Marker targets
target_symbols <- c("COL1A1", "COL1A2", "COL3A1", "COL4A1", "COL4A2",
                    "COL7A1", "COL17A1", "ELN", "FN1",
                    "MMP1", "MMP2", "MMP3", "MMP9", "MMP14", "TIMP1", "CDKN1A", "CDKN2A")

target_results <- res_df %>%
  filter(Symbol %in% target_symbols) %>%
  select(Symbol, baseMean, log2FoldChange, pvalue, padj)

write.csv(target_results, "results/ECM_collagen_MMP_targets.csv", row.names = FALSE)
print("=== TARGET COLLAGEN & MMP RESULTS ===")
print(target_results)
