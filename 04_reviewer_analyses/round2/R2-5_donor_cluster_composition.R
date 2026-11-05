################################################################################
# Reviewer 2, Comment 5
# File: R2-5_donor_cluster_composition.R
#
# Supplementary table: donor and cell numbers for every cluster at each level
#   - Atlas level:   cell types (assigned_label)
#   - Beta level:    beta-cell clusters (monocle_clusters)
#   - Lineage level: Lineage 1-3 subclusters (monocle_clusters2)
#
# Per cluster: cells, donors, ND/T2D donors and cells, largest contributing
# donor and its share of the cluster, donors needed to reach 50% of cells.
# Plus a long table of cells per donor per cluster (HPAP donors shown individually).
#
# Inputs:
#   - scRNA_integrated_harmony_classified.rds   (atlas, assigned_label)
#   - beta.integrated.rds                      (beta level, monocle_clusters)
#   - 20250805_Lin1.beta.reintegrated.rds, lin2.beta.reintegrated.rds,
#     20250806_lin3.beta.reintegrated.rds      (monocle_clusters2)
#   - R2-4_donor_ids.R (+ revision_out/GSE81608.csv, revision_out/GSE153855.csv)
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
})

source("R2-4_donor_ids.R")   # make_metadata(): harmonized donor IDs

levels_cfg <- list(
  Atlas = list(file = "/data/scratch/gmsv2524/revision/Figure_1_S1_S2/scRNA_integrated_harmony_classified.rds", cluster = "assigned_label",    prefix = "A_"),
  Beta  = list(file = "/data/scratch/gmsv2524/revision/Figure2_S3/beta.integrated.rds",                     cluster = "monocle_clusters",  prefix = "B"),
  L1    = list(file = "/data/scratch/gmsv2524/revision/Figure3_S5/20250805_Lin1.beta.reintegrated.rds",     cluster = "monocle_clusters2", prefix = "L1_C"),
  L2    = list(file = "/data/scratch/gmsv2524/revision/Figure4_S6/lin2.beta.reintegrated.rds",              cluster = "monocle_clusters2", prefix = "L2_C"),
  L3    = list(file = "/data/scratch/gmsv2524/revision/Figure6_S10/20250806_lin3.beta.reintegrated.rds",     cluster = "monocle_clusters2", prefix = "L3_C")
)

################################################################################
### 1. Cells per donor per cluster, each level
################################################################################

donor_cluster_counts <- purrr::map_dfr(names(levels_cfg), function(lv) {
  
  cfg <- levels_cfg[[lv]]
  obj <- readRDS(cfg$file)
  
  # atlas / beta objects store study in lower case
  if (!"Study" %in% colnames(obj@meta.data)) obj$Study <- obj$study
  
  md <- make_metadata(obj)
  out <- md %>%
    dplyr::mutate(Level = lv,
                  Cluster = paste0(cfg$prefix, as.character(.data[[cfg$cluster]]))) %>%
    dplyr::count(Level, Cluster, Study, donor_id, Condition, name = "n_cells")
  
  rm(obj, md); gc()
  out
})

################################################################################
### 2. Per-cluster summary
################################################################################

cluster_summary <- donor_cluster_counts %>%
  dplyr::group_by(Level, Cluster) %>%
  dplyr::arrange(dplyr::desc(n_cells), .by_group = TRUE) %>%
  dplyr::summarise(
    total_cells         = sum(n_cells),
    n_donors            = dplyr::n_distinct(donor_id),
    n_donors_ND         = dplyr::n_distinct(donor_id[Condition == "ND"]),
    n_donors_T2D        = dplyr::n_distinct(donor_id[Condition == "T2D"]),
    n_donors_other      = dplyr::n_distinct(donor_id[!Condition %in% c("ND", "T2D")]),
    cells_ND            = sum(n_cells[Condition == "ND"]),
    cells_T2D           = sum(n_cells[Condition == "T2D"]),
    n_studies           = dplyr::n_distinct(Study),
    top_donor           = dplyr::first(donor_id),
    top_donor_condition = dplyr::first(Condition),
    top_donor_pct       = 100 * dplyr::first(n_cells) / sum(n_cells),
    top2_donors_pct     = 100 * sum(head(n_cells, 2)) / sum(n_cells),
    donors_for_50pct    = which(cumsum(n_cells) / sum(n_cells) >= 0.5)[1],
    .groups = "drop"
  ) %>%
  dplyr::mutate(dplyr::across(dplyr::ends_with("_pct"), ~ round(.x, 1)))

print(cluster_summary, n = Inf, width = Inf)

################################################################################
### 3. Save (Supplementary Table: summary + long donor-by-cluster table)
################################################################################

dir.create("revision_out", showWarnings = FALSE)

readr::write_tsv(cluster_summary,      "revision_out/R2-5_cluster_donor_summary.tsv")
readr::write_tsv(donor_cluster_counts, "revision_out/R2-5_cells_per_donor_per_cluster.tsv")

capture.output(sessionInfo(), file = "revision_out/R2-5_sessionInfo.txt")

