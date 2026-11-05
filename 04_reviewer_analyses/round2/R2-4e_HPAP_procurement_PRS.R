################################################################################
# Reviewer 2, Comment 4e
# File: R2-4e_HPAP_procurement_PRS.R
#
# HPAP donors (HPAP study + GSE148073 donors with a known HPAP ID):
# procurement / isolation metadata and T2D polygenic risk scores vs
#   1. donor median pseudotime, each lineage                    (lm, per SD)
#   2. T2D pseudotime shift adjusted for each variable          (lm)
#   3. subcluster occupancy, each lineage, >= 20 cells          (beta-binomial)
#   4. ND vs T2D difference in each variable                    (Wilcoxon)
# BH correction within lineage and outcome.
#
# Inputs:
#   - 20250805_Lin1.beta.reintegrated.rds
#   - lin2.beta.reintegrated.rds
#   - 20250806_lin3.beta.reintegrated.rds
#   - R2-4_donor_ids.R (+ revision_out/GSE81608.csv, revision_out/GSE153855.csv)
#   - Donor_Summary_217.xlsx (HPAP Donor Summary, downloaded from PANC-DB)
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(readxl)
  library(glmmTMB)
})

set.seed(123)

source("R2-4_donor_ids.R")   # make_metadata(): harmonized donor IDs

lineages <- list(
  L1 = list(file = "/data/scratch/gmsv2524/revision/Figure3_S5/20250805_Lin1.beta.reintegrated.rds", pt = "Lineage_1"),
  L2 = list(file = "/data/scratch/gmsv2524/revision/Figure4_S6/lin2.beta.reintegrated.rds",          pt = "Lineage_2"),
  L3 = list(file = "/data/scratch/gmsv2524/revision/Figure6_S10/20250806_lin3.beta.reintegrated.rds", pt = "Lineage3")
)

# GSE148073 donors with a known HPAP ID (BioSample -> HPAP ID); add others if known
gse148073_hpap <- c(
  "GSE148073::SAMN14534753" = "HPAP022",
  "GSE148073::SAMN14534748" = "HPAP026"
)

################################################################################
### 1. HPAP donor metadata
################################################################################

duration_to_hours <- function(x) {
  x <- as.character(x)
  days <- suppressWarnings(as.numeric(sub(" days .*", "", x)))
  hms  <- strsplit(sub("^.* days ", "", x), ":")
  h <- sapply(hms, function(p) if (length(p) == 3) as.numeric(p[1]) + as.numeric(p[2]) / 60 + as.numeric(p[3]) / 3600 else NA_real_)
  days * 24 + h
}

hpap_meta <- readxl::read_excel("/data/scratch/gmsv2524/revision/Donor_Summary_217.xlsx", sheet = "donor") %>%
  dplyr::transmute(
    HPAP_ID            = gsub("-", "", donor_ID),
    prs_score          = as.numeric(prs_score),
    prs_sans_hla       = as.numeric(score_sans_hla),
    cold_ischemia_h    = duration_to_hours(cold_ischemia_time_DDHHMMSS),
    hospital_stay_days = as.numeric(difftime(cross_clamp_datetime_est,
                                             admission_datetime_est, units = "days")),
    dcd                = as.numeric(!is.na(dcd) & dcd == "Yes"),
    removal_time_min   = as.numeric(liver_pancreas_removal_time_minutes),
    islet_viability    = as.numeric(islet_viability_percent),
    stimulation_index  = as.numeric(gsir_si),
    total_yield_IEQ    = as.numeric(total_islet_yield_IEQ),
    ieq_per_gram       = as.numeric(ieq_per_gram_pancreas),
    pancreas_weight_g  = as.numeric(pancreas_weight_trimmed_grams)
  )

# Purity: yield-weighted mean across isolation fractions (as in R2-3)
purity <- readxl::read_excel("/data/scratch/gmsv2524/revision/Donor_Summary_217.xlsx", sheet = "islet_quality_yield") %>%
  dplyr::group_by(donor_ID) %>%
  dplyr::summarise(purity = sum(percent * yield) / sum(yield), .groups = "drop") %>%
  dplyr::mutate(HPAP_ID = gsub("-", "", donor_ID)) %>%
  dplyr::select(HPAP_ID, purity)

hpap_meta <- hpap_meta %>% dplyr::left_join(purity, by = "HPAP_ID")

variables <- c("prs_score", "prs_sans_hla", "cold_ischemia_h", "hospital_stay_days",
               "dcd", "removal_time_min", "islet_viability", "stimulation_index",
               "total_yield_IEQ", "ieq_per_gram", "purity", "pancreas_weight_g")
binary_vars <- c("dcd")

################################################################################
### 2. Donor tables (pseudotime and subcluster counts), HPAP donors only
################################################################################

to_hpap_id <- function(donor_id) {
  id <- ifelse(grepl("^HPAP::", donor_id), sub("^HPAP::", "", donor_id), NA_character_)
  id[donor_id %in% names(gse148073_hpap)] <- gse148073_hpap[donor_id[donor_id %in% names(gse148073_hpap)]]
  id
}

pt_tables  <- list()
occ_tables <- list()

for (lin in names(lineages)) {
  
  obj <- readRDS(lineages[[lin]]$file)
  pt  <- lineages[[lin]]$pt
  md  <- make_metadata(obj) %>%
    dplyr::mutate(HPAP_ID = to_hpap_id(donor_id)) %>%
    dplyr::filter(!is.na(HPAP_ID))
  
  pt_tables[[lin]] <- md %>%
    dplyr::filter(!is.na(.data[[pt]])) %>%
    dplyr::group_by(HPAP_ID, Condition) %>%
    dplyr::summarise(n_cells = dplyr::n(), median_pseudotime = median(.data[[pt]]),
                     .groups = "drop") %>%
    dplyr::mutate(Lineage = lin)
  
  md <- md %>% dplyr::mutate(subcluster = paste0(lin, "_C", monocle_clusters2))
  occ_tables[[lin]] <- md %>%
    dplyr::count(HPAP_ID, Condition, name = "n_lineage") %>%
    tidyr::crossing(subcluster = sort(unique(md$subcluster))) %>%
    dplyr::left_join(md %>% dplyr::count(HPAP_ID, subcluster, name = "n_subcluster"),
                     by = c("HPAP_ID", "subcluster")) %>%
    dplyr::mutate(n_subcluster = tidyr::replace_na(n_subcluster, 0L),
                  n_other = n_lineage - n_subcluster,
                  Lineage = lin)
  
  rm(obj, md); gc()
}

pt_tables  <- dplyr::bind_rows(pt_tables)  %>% dplyr::left_join(hpap_meta, by = "HPAP_ID")
occ_tables <- dplyr::bind_rows(occ_tables) %>% dplyr::left_join(hpap_meta, by = "HPAP_ID")

pt_tables %>%
  dplyr::group_by(Lineage) %>%
  dplyr::summarise(n_donors = dplyr::n(),
                   n_ND = sum(Condition == "ND"), n_T2D = sum(Condition == "T2D"),
                   dplyr::across(dplyr::all_of(variables), ~ sum(!is.na(.x)), .names = "n_{.col}"),
                   .groups = "drop") %>%
  print(width = Inf)

prep <- function(d, v) {
  d <- d %>% dplyr::filter(!is.na(.data[[v]]))
  d$x <- if (v %in% binary_vars) d[[v]] else as.numeric(scale(d[[v]]))
  d
}

################################################################################
### 3. Variable vs donor median pseudotime; T2D shift adjusted for variable
################################################################################

pseudotime_4e <- purrr::map_dfr(names(lineages), function(lin) {
  purrr::map_dfr(variables, function(v) {
    
    d <- prep(pt_tables %>% dplyr::filter(Lineage == lin), v)
    if (nrow(d) < 10 || dplyr::n_distinct(d$x) < 2) return(NULL)
    
    sm  <- summary(lm(median_pseudotime ~ x, data = d))$coefficients
    
    dd  <- d %>% dplyr::filter(Condition %in% c("ND", "T2D"))
    adj <- summary(lm(median_pseudotime ~ Condition + x, data = dd))$coefficients
    
    tibble::tibble(
      Lineage = lin, Variable = v, n_donors = nrow(d),
      Effect = sm["x", "Estimate"],                        # per SD (DCD: DCD vs DBD)
      CI_low = sm["x", "Estimate"] - 1.96 * sm["x", "Std. Error"],
      CI_high = sm["x", "Estimate"] + 1.96 * sm["x", "Std. Error"],
      P = sm["x", "Pr(>|t|)"],
      T2D_effect_adjusted = adj["ConditionT2D", "Estimate"],
      T2D_P_adjusted      = adj["ConditionT2D", "Pr(>|t|)"]
    )
  })
}) %>%
  dplyr::group_by(Lineage) %>%
  dplyr::mutate(FDR = p.adjust(P, method = "BH")) %>%
  dplyr::ungroup()

# Unadjusted T2D shift in the same HPAP donors, for comparison
t2d_hpap_4e <- pt_tables %>%
  dplyr::filter(Condition %in% c("ND", "T2D")) %>%
  dplyr::group_by(Lineage) %>%
  dplyr::group_modify(function(d, key) {
    sm <- summary(lm(median_pseudotime ~ Condition, data = d))$coefficients
    tibble::tibble(n_ND = sum(d$Condition == "ND"), n_T2D = sum(d$Condition == "T2D"),
                   T2D_effect = sm["ConditionT2D", "Estimate"],
                   P = sm["ConditionT2D", "Pr(>|t|)"])
  }) %>%
  dplyr::ungroup()

print(pseudotime_4e, n = Inf, width = Inf)
print(t2d_hpap_4e)

################################################################################
### 4. Variable vs subcluster occupancy (>= 20 lineage cells)
################################################################################

occupancy_4e <- purrr::map_dfr(unique(occ_tables$subcluster), function(sc) {
  purrr::map_dfr(variables, function(v) {
    
    d <- prep(occ_tables %>% dplyr::filter(subcluster == sc, n_lineage >= 20), v)
    if (nrow(d) < 10 || dplyr::n_distinct(d$x) < 2) return(NULL)
    
    fit <- tryCatch(
      glmmTMB::glmmTMB(cbind(n_subcluster, n_other) ~ x,
                       family = glmmTMB::betabinomial(link = "logit"), data = d),
      error = function(e) NULL
    )
    if (is.null(fit)) return(NULL)
    sm <- summary(fit)$coefficients$cond
    
    tibble::tibble(
      Lineage = sub("_C.*", "", sc), Subcluster = sc, Variable = v, n_donors = nrow(d),
      OR = exp(sm["x", "Estimate"]),
      CI_low = exp(sm["x", "Estimate"] - 1.96 * sm["x", "Std. Error"]),
      CI_high = exp(sm["x", "Estimate"] + 1.96 * sm["x", "Std. Error"]),
      P = sm["x", "Pr(>|z|)"]
    )
  })
}) %>%
  dplyr::group_by(Lineage) %>%
  dplyr::mutate(FDR = p.adjust(P, method = "BH")) %>%
  dplyr::ungroup() %>%
  dplyr::arrange(P)

print(occupancy_4e %>% dplyr::filter(P < 0.05), n = Inf, width = Inf)
cat("Occupancy tests:", nrow(occupancy_4e), "| FDR < 0.05:", sum(occupancy_4e$FDR < 0.05), "\n")

################################################################################
### 5. ND vs T2D difference in each variable (one row per HPAP donor)
################################################################################

donors_4e <- pt_tables %>%
  dplyr::distinct(HPAP_ID, Condition, dplyr::across(dplyr::all_of(variables))) %>%
  dplyr::filter(Condition %in% c("ND", "T2D"))

group_4e <- purrr::map_dfr(variables, function(v) {
  d <- donors_4e %>% dplyr::filter(!is.na(.data[[v]]))
  tibble::tibble(
    Variable = v,
    n_ND = sum(d$Condition == "ND"), n_T2D = sum(d$Condition == "T2D"),
    median_ND  = median(d[[v]][d$Condition == "ND"]),
    median_T2D = median(d[[v]][d$Condition == "T2D"]),
    P = if (v %in% binary_vars) fisher.test(table(d$Condition, d[[v]]))$p.value
    else wilcox.test(d[[v]] ~ d$Condition, exact = FALSE)$p.value
  )
}) %>%
  dplyr::mutate(FDR = p.adjust(P, method = "BH"))

print(group_4e, n = Inf, width = Inf)

################################################################################
### 6. Save
################################################################################

dir.create("revision_out", showWarnings = FALSE)

readr::write_tsv(pseudotime_4e, "revision_out/R2-4e_HPAP_pseudotime.tsv")
readr::write_tsv(t2d_hpap_4e,   "revision_out/R2-4e_HPAP_T2D_unadjusted.tsv")
readr::write_tsv(occupancy_4e,  "revision_out/R2-4e_HPAP_occupancy.tsv")
readr::write_tsv(group_4e,      "revision_out/R2-4e_HPAP_ND_vs_T2D.tsv")

capture.output(sessionInfo(), file = "revision_out/R2-4e_sessionInfo.txt")

