################################################################################
# Reviewer 2, Comment 1
# File: R2-1_cluster_mapping_table.R
#
# Table S22: mapping between cluster levels
#   - Atlas level:   cell types (assigned_label)          -> A_<label>
#   - Beta level:    beta-cell clusters (monocle_clusters) -> B<n>
#   - Lineage level: subclusters (monocle_clusters2)       -> L1_C<n>, L2_C<n>, L3_C<n>
#
# Cross-tabulates existing cluster labels by cell ID. No new analysis.
#
# Inputs:
#   - scRNA_integrated_harmony_classified.rds
#   - beta.integrated.rds
#   - 20250805_Lin1.beta.reintegrated.rds, lin2.beta.reintegrated.rds,
#     20250806_lin3.beta.reintegrated.rds
#
# Output:
#   - revision_out/R2-1_Table_S22_cluster_mapping.xlsx
#       sheet "Beta_to_Atlas":   atlas label of the cells in each beta cluster
#       sheet "Lineage_to_Beta": beta cluster of the cells in each lineage cluster
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(purrr)
})

labels_of <- function(file, column, prefix) {
  obj <- readRDS(file)
  out <- tibble::tibble(cell_id = colnames(obj),
                        label   = paste0(prefix, as.character(obj@meta.data[[column]])))
  rm(obj); gc()
  out
}

atlas <- labels_of("data/scRNA_integrated_harmony_classified.rds", "assigned_label",   "A_")
beta  <- labels_of("data/beta.integrated.rds",                     "monocle_clusters", "B")

lineages <- purrr::imap_dfr(
  c(L1 = "data/lin1.beta.reintegrated.rds",
    L2 = "data/lin2.beta.reintegrated.rds",
    L3 = "data/lin3.beta.reintegrated.rds"),
  function(f, lv) labels_of(f, "monocle_clusters2", paste0(lv, "_C")) %>%
    dplyr::mutate(Lineage = lv)
)

cat("Beta cells found in atlas:", sum(beta$cell_id %in% atlas$cell_id), "/", nrow(beta), "\n")
cat("Lineage cells found in beta object:", sum(lineages$cell_id %in% beta$cell_id), "/",
    nrow(lineages), "\n")

################################################################################
### 1. Beta cluster -> atlas cell type
################################################################################

beta_to_atlas <- beta %>%
  dplyr::rename(Beta_cluster = label) %>%
  dplyr::left_join(atlas %>% dplyr::rename(Atlas_label = label), by = "cell_id") %>%
  dplyr::count(Beta_cluster, Atlas_label, name = "n_cells") %>%
  dplyr::group_by(Beta_cluster) %>%
  dplyr::mutate(pct_of_beta_cluster = round(100 * n_cells / sum(n_cells), 1)) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(as.numeric(sub("^B", "", Beta_cluster)), dplyr::desc(n_cells))

################################################################################
### 2. Lineage cluster -> beta cluster
################################################################################

lineage_to_beta <- lineages %>%
  dplyr::rename(Lineage_cluster = label) %>%
  dplyr::left_join(beta %>% dplyr::rename(Beta_cluster = label), by = "cell_id") %>%
  dplyr::count(Lineage, Lineage_cluster, Beta_cluster, name = "n_cells") %>%
  dplyr::group_by(Lineage_cluster) %>%
  dplyr::mutate(pct_of_lineage_cluster = round(100 * n_cells / sum(n_cells), 1)) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(Lineage, as.numeric(sub(".*_C", "", Lineage_cluster)), dplyr::desc(n_cells))

print(beta_to_atlas, n = Inf)
print(lineage_to_beta, n = Inf)

################################################################################
### 3. Save
################################################################################

dir.create("revision_out", showWarnings = FALSE)
readr::write_tsv(beta_to_atlas,   "revision_out/R2-1_Table_S20_Beta_to_Atlas.tsv")
readr::write_tsv(lineage_to_beta, "revision_out/R2-1_Table_S20_Lineage_to_Beta.tsv")
