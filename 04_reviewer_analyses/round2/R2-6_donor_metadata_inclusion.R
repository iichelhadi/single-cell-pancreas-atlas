################################################################################
# Reviewer 2, Comment 6
# File: R2-6_donor_metadata_inclusion.R
#
# 1. Complete donor-level metadata table (all beta-cell donors): study, condition,
#    age, BMI, HbA1c (HPAP gaps filled from the PANC-DB Donor Summary)
# 2. Analysis-inclusion table: for each donor and lineage, cell number and
#    whether the donor entered each donor-level analysis
#
# Inputs:
#   - beta.integrated.rds
#   - 20250805_Lin1.beta.reintegrated.rds, lin2.beta.reintegrated.rds,
#     20250806_lin3.beta.reintegrated.rds
#   - R2-4_donor_ids.R (+ revision_out/GSE81608.csv, revision_out/GSE153855.csv,
#     Donor_Summary_217.xlsx)
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
})

source("R2-4_donor_ids.R")   # make_metadata(): harmonized donor IDs + HPAP metadata fill

lineage_files <- list(
  L1 = "/data/scratch/gmsv2524/revision/Figure3_S5/20250805_Lin1.beta.reintegrated.rds",
  L2 = "/data/scratch/gmsv2524/revision/Figure4_S6/lin2.beta.reintegrated.rds",
  L3 = "/data/scratch/gmsv2524/revision/Figure6_S10/20250806_lin3.beta.reintegrated.rds"
)

################################################################################
### 1. Complete donor metadata (all beta-cell donors)
################################################################################

beta <- readRDS("/data/scratch/gmsv2524/revision/Figure2_S3/beta.integrated.rds")
if (!"Study" %in% colnames(beta@meta.data)) beta$Study <- beta$study

donor_metadata <- make_metadata(beta) %>%
  dplyr::group_by(Study, donor_id) %>%
  dplyr::summarise(
    Condition     = dplyr::first(Condition),
    Age           = dplyr::first(na.omit(Age)),
    BMI           = dplyr::first(na.omit(BMI)),
    HbA1c         = dplyr::first(na.omit(Hba1c)),
    n_beta_cells  = dplyr::n(),
    .groups = "drop"
  ) %>%
  dplyr::arrange(Study, donor_id)

rm(beta); gc()

donor_metadata %>%
  dplyr::group_by(Study) %>%
  dplyr::summarise(n_donors = dplyr::n(),
                   n_Age = sum(!is.na(Age)), n_BMI = sum(!is.na(BMI)),
                   n_HbA1c = sum(!is.na(HbA1c)), .groups = "drop") %>%
  print(n = Inf)

donor_metadata %>%
  dplyr::filter(grepl("HPAP059|HPAP085|HPAP091", donor_id)) %>%
  print()

################################################################################
### 2. Analysis-inclusion table (donor x lineage)
################################################################################

inclusion <- purrr::map_dfr(names(lineage_files), function(lin) {
  obj <- readRDS(lineage_files[[lin]])
  out <- make_metadata(obj) %>%
    dplyr::count(donor_id, name = "n_cells") %>%
    dplyr::mutate(Lineage = lin)
  rm(obj); gc()
  out
}) %>%
  dplyr::left_join(donor_metadata %>% dplyr::select(-n_beta_cells), by = "donor_id") %>%
  dplyr::mutate(
    T2D_vs_ND_pseudotime   = Condition %in% c("ND", "T2D"),                        # 4a
    trait_HbA1c            = !is.na(HbA1c),                                         # 4b
    trait_Age              = !is.na(Age),
    trait_BMI              = !is.na(BMI),
    joint_traits           = !is.na(HbA1c) & !is.na(Age) & !is.na(BMI),             # 4b/4d
    adult                  = !is.na(Age) & Age >= 18,                               # 4d
    min_10_cells           = n_cells >= 10,                                         # sensitivity
    occupancy_min_20_cells = n_cells >= 20 & Condition %in% c("ND", "T2D")          # 4c primary
  ) %>%
  dplyr::select(Lineage, Study, donor_id, Condition, Age, BMI, HbA1c, n_cells,
                T2D_vs_ND_pseudotime:occupancy_min_20_cells) %>%
  dplyr::arrange(Lineage, Study, donor_id)

inclusion %>%
  dplyr::group_by(Lineage) %>%
  dplyr::summarise(dplyr::across(T2D_vs_ND_pseudotime:occupancy_min_20_cells, sum), .groups = "drop") %>%
  print(width = Inf)

################################################################################
### 3. Save (Table S2: donor metadata; analysis-inclusion table)
################################################################################

dir.create("revision_out", showWarnings = FALSE)

readr::write_tsv(donor_metadata, "revision_out/R2-6_donor_metadata.tsv")
readr::write_tsv(inclusion,      "revision_out/R2-6_donor_analysis_inclusion.tsv")
