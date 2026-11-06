################################################################################
# Reviewer 2, CODE-3 (sensitivity)
# File: CODE3_R2-4b_dedup_sensitivity.R
#
# Lineage 2 donor pseudotime-trait associations (R2-4b single-trait models),
# with and without the redundant GSE148073 cell observations identified by
# CODE3_GSE148073_final_audit.R. Pseudotime estimates are not recomputed.
#
# 15 specifications = 3 traits (HbA1c, Age, BMI) x 5 analyses:
#   donor median (primary), >= 10 cells, >= 20 cells, donor mean,
#   sqrt(cell-count) weighted.  Model: outcome ~ trait (per SD) + (1 | Study), LRT.
#
# Inputs:
#   - lin2.beta.reintegrated.rds
#   - R2-4_donor_ids.R
#   - CODE3_redundant_cell_ids.csv (from CODE3_GSE148073_final_audit.R)
# Output:
#   - CODE3_R2-4b_dedup_sensitivity.tsv (Table R8)
################################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tibble)
  # library(lme4)
})

set.seed(123)

source("R2-4_donor_ids.R")   # make_metadata(): harmonized donor IDs

lin2 <- readRDS("/data/scratch/gmsv2524/revision/Figure4_S6/lin2.beta.reintegrated.rds")
dup_cells <- read.csv("/data/scratch/gmsv2524/revision2/CODE3_redundant_cell_ids.csv")$cell_id

pt     <- "Lineage_2"
traits <- c("Hba1c", "Age", "BMI")

################################################################################
### 1. Donor table and models (identical to R2-4b_donor_pseudotime_traits.R)
################################################################################

donor_table <- function(md, pt) {
  md %>%
    dplyr::filter(!is.na(.data[[pt]])) %>%
    dplyr::group_by(donor_id, Study) %>%
    dplyr::summarise(
      n_cells           = dplyr::n(),
      median_pseudotime = median(.data[[pt]]),
      mean_pseudotime   = mean(.data[[pt]]),
      Age       = dplyr::first(na.omit(as.numeric(Age))),
      BMI       = dplyr::first(na.omit(as.numeric(BMI))),
      Hba1c     = dplyr::first(na.omit(as.numeric(Hba1c))),
      Condition = dplyr::first(na.omit(Condition)),
      .groups = "drop"
    )
}

fit_lmer <- function(form, dat, weighted) {
  dat$w <- if (isTRUE(weighted)) sqrt(dat$n_cells) else rep(1, nrow(dat))
  lme4::lmer(form, data = dat, weights = w, REML = FALSE)
}

run_trait_model <- function(data, trait, outcome = "median_pseudotime",
                            min_cells = 1, weighted = FALSE) {
  dat <- data %>%
    dplyr::filter(n_cells >= min_cells, !is.na(.data[[trait]]), !is.na(.data[[outcome]]))
  dat$trait_z <- as.numeric(scale(dat[[trait]]))
  
  fit  <- fit_lmer(as.formula(paste0(outcome, " ~ trait_z + (1 | Study)")), dat, weighted)
  null <- fit_lmer(as.formula(paste0(outcome, " ~ 1 + (1 | Study)")), dat, weighted)
  sm   <- summary(fit)$coefficients
  
  tibble::tibble(
    Trait         = trait,
    N_donors      = nrow(dat),
    Effect_per_SD = sm["trait_z", "Estimate"],
    P             = anova(null, fit)$`Pr(>Chisq)`[2]
  )
}

run_all <- function(dt) {
  specs <- list(
    "Donor median (primary)"                  = list(outcome = "median_pseudotime", min_cells = 1,  weighted = FALSE),
    "Donor median, >=10 cells"                = list(outcome = "median_pseudotime", min_cells = 10, weighted = FALSE),
    "Donor median, >=20 cells"                = list(outcome = "median_pseudotime", min_cells = 20, weighted = FALSE),
    "Donor mean"                              = list(outcome = "mean_pseudotime",   min_cells = 1,  weighted = FALSE),
    "Donor median, sqrt(cell-count) weighted" = list(outcome = "median_pseudotime", min_cells = 1,  weighted = TRUE)
  )
  dplyr::bind_rows(lapply(names(specs), function(a) {
    s <- specs[[a]]
    dplyr::bind_rows(lapply(traits, function(tr)
      run_trait_model(dt, tr, outcome = s$outcome, min_cells = s$min_cells,
                      weighted = s$weighted))) %>%
      dplyr::mutate(Analysis = a, .before = 1)
  }))
}

################################################################################
### 2. Original vs deduplicated
################################################################################

md <- make_metadata(lin2)
stopifnot("cell_id" %in% colnames(md))

n_removed <- sum(md$cell_id %in% dup_cells & !is.na(md[[pt]]))
cat("Redundant cells removed from Lineage 2 (with pseudotime):", n_removed, "\n")

orig  <- run_all(donor_table(md, pt))
dedup <- run_all(donor_table(md[!md$cell_id %in% dup_cells, ], pt))

sens <- orig %>%
  dplyr::rename(N_donors_original = N_donors, Effect_original = Effect_per_SD,
                P_original = P) %>%
  dplyr::inner_join(dedup %>%
                      dplyr::rename(N_donors_dedup = N_donors, Effect_dedup = Effect_per_SD,
                                    P_dedup = P),
                    by = c("Analysis", "Trait")) %>%
  dplyr::mutate(Effect_difference = Effect_dedup - Effect_original)

print(as.data.frame(sens), digits = 3)
cat("Max |effect difference|:", max(abs(sens$Effect_difference)), "\n")
cat("Donor inclusion unchanged:", all(sens$N_donors_original == sens$N_donors_dedup), "\n")
cat("P < 0.05 (deduplicated):", sum(sens$P_dedup < 0.05), "of", nrow(sens), "\n")

readr::write_tsv(sens, "/data/scratch/gmsv2524/revision2/CODE3_R2-4b_dedup_sensitivity.tsv")