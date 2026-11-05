################################################################################
# Reviewer 2, Comment 7
# File: R2-7_donor_paired_pseudobulk.R
#
# Lineage 2 C2 vs C5, donor-paired pseudobulk (revised Figure 4L, Table S9)
#   - Raw RNA counts summed per donor x cluster
#   - Donors with >= 5 cells in BOTH clusters (metadata-defined groups excluded)
#   - DESeq2 ~ donor_id + cluster; median-of-ratios (primary) and poscounts
#   - Direction check against the original Figure 4L results
#
# Inputs:
#   - lin2.beta.reintegrated.rds
#   - R2-4_donor_ids.R (+ revision_out/GSE81608.csv, GSE153855.csv, Donor_Summary_217.xlsx)
#   - Fig4L_pseudobulk_DE.tsv (original Figure 4L source data)
################################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(DESeq2)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  library(ggpubr)
})

set.seed(123)

source("R2-4_donor_ids.R")   # make_metadata(): harmonized donor IDs

lin2 <- readRDS("/data/scratch/gmsv2524/revision/Figure4_S6/lin2.beta.reintegrated.rds")
md   <- make_metadata(lin2)

################################################################################
### 1. Donors with >= 5 cells in both C2 and C5
################################################################################

pairing <- md %>%
  dplyr::filter(monocle_clusters2 %in% c("2", "5")) %>%
  dplyr::count(donor_id, Study, Condition, monocle_clusters2, name = "n_cells") %>%
  tidyr::pivot_wider(names_from = monocle_clusters2, values_from = n_cells,
                     values_fill = 0, names_prefix = "C")

paired <- pairing %>%
  dplyr::filter(C2 >= 5, C5 >= 5, !grepl("::metadata::", donor_id))

cat("Paired donors:", nrow(paired), "| studies:", dplyr::n_distinct(paired$Study), "\n")
print(paired, n = Inf)

################################################################################
### 2. Pseudobulk: sum raw counts per donor x cluster
################################################################################

meta <- md %>%
  dplyr::filter(donor_id %in% paired$donor_id, monocle_clusters2 %in% c("2", "5")) %>%
  dplyr::mutate(cluster = paste0("C", monocle_clusters2),
                pb_sample = paste(donor_id, cluster, sep = "__"))

raw_counts <- GetAssayData(lin2, assay = "RNA", slot = "counts")[, meta$cell_id]

pb_counts <- sapply(split(meta$cell_id, meta$pb_sample),
                    function(cells) Matrix::rowSums(raw_counts[, cells, drop = FALSE]))
pb_counts <- round(pb_counts)

pb_coldata <- meta %>%
  dplyr::count(pb_sample, donor_id, Study, Condition, cluster, name = "n_cells") %>%
  as.data.frame()
rownames(pb_coldata) <- pb_coldata$pb_sample
pb_coldata <- pb_coldata[colnames(pb_counts), ]
pb_coldata$donor_id <- factor(pb_coldata$donor_id)
pb_coldata$cluster  <- factor(pb_coldata$cluster, levels = c("C5", "C2"))


# low-count filter
cts <- pb_counts[rowSums(pb_counts >= 10) >= 3, ]
cat("Pseudobulk samples:", ncol(cts), "| genes retained:", nrow(cts), "\n")

################################################################################
### 3. DESeq2: median-of-ratios (primary) and poscounts
################################################################################

dds_mor <- DESeq(DESeqDataSetFromMatrix(cts, pb_coldata, design = ~ donor_id + cluster))
res_mor <- results(dds_mor, contrast = c("cluster", "C2", "C5"), alpha = 0.05) %>%
  as.data.frame() %>% tibble::rownames_to_column("gene")

dds_pos <- DESeqDataSetFromMatrix(cts, pb_coldata, design = ~ donor_id + cluster)
dds_pos <- DESeq(estimateSizeFactors(dds_pos, type = "poscounts"))
res_pos <- results(dds_pos, contrast = c("cluster", "C2", "C5"), alpha = 0.05) %>%
  as.data.frame() %>% tibble::rownames_to_column("gene")

compare <- res_mor %>%
  dplyr::select(gene, LFC_MOR = log2FoldChange, padj_MOR = padj) %>%
  dplyr::inner_join(res_pos %>% dplyr::select(gene, LFC_pos = log2FoldChange, padj_pos = padj),
                    by = "gene")

cat("LFC Spearman (MOR vs poscounts):",
    cor(compare$LFC_MOR, compare$LFC_pos, use = "complete.obs", method = "spearman"), "\n")
cat("FDR < 0.05  MOR:", sum(compare$padj_MOR < 0.05, na.rm = TRUE),
    "| poscounts:", sum(compare$padj_pos < 0.05, na.rm = TRUE), "\n")
cat("FDR < 0.05 & |LFC| >= 1  MOR:",
    sum(compare$padj_MOR < 0.05 & abs(compare$LFC_MOR) >= 1, na.rm = TRUE),
    "| poscounts:",
    sum(compare$padj_pos < 0.05 & abs(compare$LFC_pos) >= 1, na.rm = TRUE), "\n")

################################################################################
### 4. Direction check against the original Figure 4L
################################################################################

old <- read.delim("/data/scratch/gmsv2524/revision/SourceData/Figure4_S6//Fig4L_pseudobulk_DE.tsv") %>%
  dplyr::transmute(gene = genes, old_LFC = log2FoldChange, old_padj = padj)

old_sig <- old %>%
  dplyr::filter(!is.na(old_padj), old_padj <= 0.05, abs(old_LFC) >= 1) %>%
  dplyr::inner_join(res_mor %>% dplyr::select(gene, new_LFC = log2FoldChange), by = "gene")

cat("Original significant genes:", nrow(old_sig),
    "| same direction in donor-paired analysis:",
    sum(sign(old_sig$old_LFC) == sign(old_sig$new_LFC)), "\n")

################################################################################
### 5. Revised Figure 4L: effect sizes for highlighted genes
################################################################################

gene_order <- c("NKX6-1", "PAX6", "INS", "MAFA", "IAPP", "G6PC2",
                "DDIT3", "HSPA5", "ATF4", "XBP1",
                "TM4SF4", "S100A10", "CPA1", "CTRB2", "PRSS1", "SPINK1", "REG1A", "REG1B")
gene_group <- setNames(c(rep("Beta-cell identity", 6), rep("ER stress-associated", 4),
                         rep("Exocrine-associated", 8)), gene_order)

fig4L_df <- res_mor %>%
  dplyr::filter(gene %in% gene_order) %>%
  dplyr::mutate(
    group   = gene_group[gene],
    ci_low  = log2FoldChange - 1.96 * lfcSE,
    ci_high = log2FoldChange + 1.96 * lfcSE,
    significance = dplyr::case_when(is.na(padj) ~ "FDR not estimable",
                                    padj < 0.05 ~ "FDR < 0.05",
                                    TRUE        ~ "FDR ≥ 0.05"),
    gene = factor(gene, levels = rev(gene_order))
  )

p_fig4L <- ggplot(fig4L_df, aes(x = log2FoldChange, y = gene)) +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.8) +
  geom_errorbarh(aes(xmin = ci_low, xmax = ci_high), height = 0, linewidth = 0.8) +
  geom_point(aes(shape = significance), size = 3) +
  scale_shape_manual(values = c("FDR < 0.05" = 16, "FDR ≥ 0.05" = 1, "FDR not estimable" = 4)) +
  facet_grid(group ~ ., scales = "free_y", space = "free_y", switch = "y") +
  labs(x = expression(log[2]~fold~change~"(C2 vs C5)"), y = NULL, shape = NULL) +
  ggpubr::theme_pubr(legend = "bottom") +
  theme(strip.background = element_blank(), strip.placement = "outside",
        strip.text.y.left = element_text(angle = 0, face = "bold", size = 13),
        axis.text.y = element_text(face = "italic", size = 12),
        axis.text.x = element_text(face = "bold", size = 12),
        axis.title.x = element_text(face = "bold", size = 14),
        panel.spacing.y = unit(0.25, "lines"))

p_fig4L

################################################################################
### 6. Save
################################################################################

dir.create("revision_out", showWarnings = FALSE)

write.table(pb_counts, "revision_out/R2-7_L2_C2_C5_donor_pseudobulk_counts.tsv",
            sep = "\t", quote = FALSE, col.names = NA)
readr::write_tsv(pb_coldata, "revision_out/R2-7_L2_C2_C5_donor_pseudobulk_coldata.tsv")
readr::write_tsv(res_mor,    "revision_out/R2-7_L2_C2_vs_C5_median_ratio.tsv")   # Table S9
readr::write_tsv(res_pos,    "revision_out/R2-7_L2_C2_vs_C5_poscounts.tsv")
readr::write_tsv(fig4L_df,   "revision_out/R2-7_Figure4L_source_data.tsv")

ggsave("revision_out/R2-7_Figure4L_effectsize.pdf", p_fig4L, width = 7.5, height = 6.5)
