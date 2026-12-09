library(clusterProfiler)
library(org.Hs.eg.db)
library(tidyverse)

res_df <- read.csv("results/DESeq2_all_genes.csv") %>%
  filter(!is.na(padj) & !is.na(Symbol))

# Filter significantly downregulated (suppressed in aging) and upregulated (induced in aging) genes
down_genes <- res_df %>% filter(padj < 0.05 & log2FoldChange < -1) %>% pull(Symbol) %>% unique()
up_genes   <- res_df %>% filter(padj < 0.05 & log2FoldChange > 1)  %>% pull(Symbol) %>% unique()
bg_genes   <- res_df %>% pull(Symbol) %>% unique()

# Run GO Biological Process enrichment using Gene Symbols
ego_down <- enrichGO(gene = down_genes, universe = bg_genes, OrgDb = org.Hs.eg.db,
                     keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH", qvalueCutoff = 0.05)

ego_up <- enrichGO(gene = up_genes, universe = bg_genes, OrgDb = org.Hs.eg.db,
                   keyType = "SYMBOL", ont = "BP", pAdjustMethod = "BH", qvalueCutoff = 0.05)

ego_down_df <- as.data.frame(ego_down)
ego_up_df   <- as.data.frame(ego_up)

write.csv(ego_down_df, "results/GO_BP_downregulated_in_aging.csv", row.names = FALSE)
write.csv(ego_up_df,   "results/GO_BP_upregulated_in_aging.csv",   row.names = FALSE)

print("=== TOP 10 SUPPRESSED GO PATHWAYS IN SENESCENCE ===")
print(ego_down_df %>% select(ID, Description, GeneRatio, p.adjust) %>% head(10))

print("=== TOP 10 UPREGULATED GO PATHWAYS IN SENESCENCE ===")
print(ego_up_df %>% select(ID, Description, GeneRatio, p.adjust) %>% head(10))
