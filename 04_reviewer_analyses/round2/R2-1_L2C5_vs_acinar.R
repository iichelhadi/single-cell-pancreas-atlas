################################################################################
# Reviewer 2, Comment 1
# File: R2-1_L2C5_vs_acinar.R
#
# Lineage 2 cluster 5 (L2_C5) versus atlas acinar cells.
# L2_C5 is taken from the Lineage 2 object (monocle_clusters2 == "5"),
# NOT beta-cell-level cluster 5 (used in error for the previous Figure R3 /
# Rebuttal Files 1-2).
#
# Inputs:
#   - lin2.beta.reintegrated.rds
#   - scRNA_integrated_harmony_classified.rds
#   - R2-4_donor_ids.R (+ revision_out/GSE81608.csv, GSE153855.csv, Donor_Summary_217.xlsx)
#
# Outputs (revision_out/):
#   - R2-1_L2_C5_vs_acinar_DotPlot.pdf          (Figure R1)
#   - R2-1_L2_C5_vs_acinar_marker_comparison.tsv
################################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(presto)
})

set.seed(123)

source("R2-4_donor_ids.R")   # make_metadata(): harmonized donor IDs

################################################################################
### 1. L2_C5 and acinar cells
################################################################################

lin2          <- readRDS("/data/scratch/gmsv2524/revision/Figure4_S6/lin2.beta.reintegrated.rds")
merged_seurat <- readRDS("/data/scratch/gmsv2524/revision/Figure_1_S1_S2/scRNA_integrated_harmony_classified.rds")

l2_c5_cells  <- colnames(lin2)[as.character(lin2$monocle_clusters2) == "5"]
acinar_cells <- colnames(merged_seurat)[grepl("Acinar", merged_seurat$assigned_label,
                                              ignore.case = TRUE)]

cat("L2_C5 cells:", length(l2_c5_cells),
    "| present in atlas:", sum(l2_c5_cells %in% colnames(merged_seurat)),
    "| acinar cells:", length(acinar_cells), "\n")

# Donors contributing to L2_C5
md5 <- make_metadata(lin2) %>% dplyr::filter(cell_id %in% l2_c5_cells)
cat("L2_C5 donors (all):", dplyr::n_distinct(md5$donor_id),
    "| confirmed donor IDs:", dplyr::n_distinct(md5$donor_id[!grepl("::metadata::", md5$donor_id)]),
    "| studies:", dplyr::n_distinct(md5$Study), "\n")

################################################################################
### 2. Comparison object
################################################################################

comparison_obj <- subset(merged_seurat,
                         cells = c(intersect(l2_c5_cells, colnames(merged_seurat)), acinar_cells))

comparison_obj$comparison_group <- ifelse(colnames(comparison_obj) %in% l2_c5_cells,
                                          "L2_C5", "Acinar")
DefaultAssay(comparison_obj) <- "RNA"
Idents(comparison_obj) <- "comparison_group"

print(table(comparison_obj$comparison_group))

################################################################################
### 3. Marker dot plot (Figure R1)
################################################################################

markers <- c("CPA1", "PRSS1", "PRSS2", "REG1A", "CTRB2",
             "INS", "IAPP", "PCSK1", "CPE", "PDX1", "NKX6-1")
markers <- markers[markers %in% rownames(comparison_obj)]

p_r1 <- DotPlot(comparison_obj, features = markers, group.by = "comparison_group") +
  RotatedAxis()

################################################################################
### 4. Marker statistics (unscaled; pct_in / pct_out = % cells expressing)
################################################################################

marker_results <- presto::wilcoxauc(comparison_obj,
                                    group_by = "comparison_group",
                                    assay = "data",
                                    seurat_assay = "RNA") %>%
  dplyr::filter(group == "L2_C5", feature %in% markers) %>%
  dplyr::arrange(match(feature, markers))

print(marker_results)

################################################################################
### 5. Save
################################################################################

dir.create("revision_out", showWarnings = FALSE)

ggsave("revision_out/R2-1_L2_C5_vs_acinar_DotPlot.pdf", p_r1, width = 8, height = 4.5)
readr::write_tsv(marker_results, "revision_out/R2-1_L2_C5_vs_acinar_marker_comparison.tsv")
writeLines(capture.output(sessionInfo()), "revision_out/R2-1_sessionInfo.txt")
