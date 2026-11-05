################################################################################
# Reviewer 2, Comment 4d
# File: R2-4d_trait_confounding_adults.R
#
# 1. Spearman correlations among donor age, BMI and HbA1c (all donors; adults)
# 2. Variance inflation factors (joint model, study as fixed effect)
# 3. Key analyses repeated in adult donors only (age >= 18 years):
#    a. donor median pseudotime vs HbA1c / age / BMI, single-trait and joint (as 4b),
#       unweighted and as specified in 4b (>= 10 cells, weighted by n cells)
#    b. donor median pseudotime, T2D vs ND (as 4a)
#    c. Lineage 2 subcluster occupancy, T2D vs ND, >= 20 cells (as 4c)
#
# Donors without recorded age are excluded from adult-only analyses.
#
# Inputs:
#   - 20250805_Lin1.beta.reintegrated.rds
#   - lin2.beta.reintegrated.rds
#   - 20250806_lin3.beta.reintegrated.rds
#   - R2-4_donor_ids.R (+ revision_out/GSE81608.csv, revision_out/GSE153855.csv)
################################################################################

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(lme4)
  library(glmmTMB)
  library(car)
})

set.seed(123)

source("R2-4_donor_ids.R")   # make_metadata(): harmonized donor IDs

lineages <- list(
  L1 = list(file = "/data/scratch/gmsv2524/revision/Figure3_S5/20250805_Lin1.beta.reintegrated.rds", pt = "Lineage_1"),
  L2 = list(file = "/data/scratch/gmsv2524/revision/Figure4_S6/lin2.beta.reintegrated.rds",          pt = "Lineage_2"),
  L3 = list(file = "/data/scratch/gmsv2524/revision/Figure6_S10/20250806_lin3.beta.reintegrated.rds", pt = "Lineage3")
)

traits <- c("Hba1c", "Age", "BMI")
ADULT_AGE <- 18

################################################################################
### 1. Donor tables per lineage (pseudotime, traits, subcluster counts)
################################################################################

donor_tables <- list()
occupancy_l2 <- NULL

for (lin in names(lineages)) {
  
  obj <- readRDS(lineages[[lin]]$file)
  pt  <- lineages[[lin]]$pt
  md  <- make_metadata(obj)
  
  donor_tables[[lin]] <- md %>%
    dplyr::filter(!is.na(.data[[pt]])) %>%
    dplyr::group_by(donor_id, Study) %>%
    dplyr::summarise(
      n_cells           = dplyr::n(),
      median_pseudotime = median(.data[[pt]]),
      Age       = dplyr::first(na.omit(as.numeric(Age))),
      BMI       = dplyr::first(na.omit(as.numeric(BMI))),
      Hba1c     = dplyr::first(na.omit(as.numeric(Hba1c))),
      Condition = dplyr::first(na.omit(Condition)),
      .groups = "drop"
    ) %>%
    dplyr::mutate(Lineage = lin)
  
  if (lin == "L2") {
    md2 <- md %>% dplyr::mutate(subcluster = paste0("L2_C", monocle_clusters2))
    occupancy_l2 <- md2 %>%
      dplyr::count(donor_id, Study, Condition, name = "n_lineage") %>%
      tidyr::crossing(subcluster = sort(unique(md2$subcluster))) %>%
      dplyr::left_join(md2 %>% dplyr::count(donor_id, subcluster, name = "n_subcluster"),
                       by = c("donor_id", "subcluster")) %>%
      dplyr::mutate(n_subcluster = tidyr::replace_na(n_subcluster, 0L),
                    n_other = n_lineage - n_subcluster)
  }
  
  rm(obj, md); gc()
}

donor_tables <- dplyr::bind_rows(donor_tables)

# One row per donor across all lineages (for trait correlations)
donors_all <- donor_tables %>%
  dplyr::distinct(donor_id, Study, Age, BMI, Hba1c, Condition)


adult_ids <- donors_all$donor_id[!is.na(donors_all$Age) & donors_all$Age >= ADULT_AGE]

cat("Donors:", nrow(donors_all), "| adults:", length(adult_ids),
    "| age missing:", sum(is.na(donors_all$Age)), "\n")

################################################################################
### 2. Pairwise trait correlations (all donors and adults)
################################################################################

trait_correlations <- function(d, label) {
  purrr::map_dfr(combn(traits, 2, simplify = FALSE), function(x) {
    dd <- d %>% dplyr::select(dplyr::all_of(x)) %>% tidyr::drop_na()
    tst <- cor.test(dd[[x[1]]], dd[[x[2]]], method = "spearman", exact = FALSE)
    tibble::tibble(Donors = label, Trait_1 = x[1], Trait_2 = x[2],
                   n_donors = nrow(dd), rho = unname(tst$estimate), P = tst$p.value)
  })
}

cor_4d <- dplyr::bind_rows(
  trait_correlations(donors_all, "All"),
  trait_correlations(donors_all %>% dplyr::filter(donor_id %in% adult_ids), "Adults")
)

print(cor_4d, n = Inf, width = Inf)

################################################################################
### 3. Variance inflation factors (joint model, study fixed effect)
################################################################################

vif_4d <- purrr::map_dfr(names(lineages), function(lin) {
  d <- donor_tables %>%
    dplyr::filter(Lineage == lin, !is.na(Hba1c), !is.na(Age), !is.na(BMI))
  fit <- lm(median_pseudotime ~ Hba1c + Age + BMI + Study, data = d)
  v <- car::vif(fit)
  v <- if (is.matrix(v)) v[traits, "GVIF"] else v[traits]
  tibble::tibble(Lineage = lin, Trait = traits, VIF = unname(v), n_donors = nrow(d))
})

print(vif_4d, n = Inf)

################################################################################
### 4. Models
################################################################################

# Single trait (per SD) + (1 | Study)
single_trait <- function(d, trait, weighted = FALSE) {
  d <- d %>% dplyr::filter(!is.na(.data[[trait]]))
  d$trait_z <- as.numeric(scale(d[[trait]]))
  d$w <- if (weighted) d$n_cells else rep(1, nrow(d))
  full <- lme4::lmer(median_pseudotime ~ trait_z + (1 | Study), data = d, weights = w, REML = FALSE)
  null <- lme4::lmer(median_pseudotime ~ 1 + (1 | Study), data = d, weights = w, REML = FALSE)
  sm <- summary(full)$coefficients
  tibble::tibble(Model = "Single trait", Trait = trait, N_donors = nrow(d),
                 N_studies = dplyr::n_distinct(d$Study),
                 Effect_per_SD = sm["trait_z", "Estimate"],
                 CI_low  = sm["trait_z", "Estimate"] - 1.96 * sm["trait_z", "Std. Error"],
                 CI_high = sm["trait_z", "Estimate"] + 1.96 * sm["trait_z", "Std. Error"],
                 P = anova(null, full)$`Pr(>Chisq)`[2])
}

# HbA1c + Age + BMI + (1 | Study)
joint_traits <- function(d, weighted = FALSE) {
  d <- d %>%
    dplyr::filter(!is.na(Hba1c), !is.na(Age), !is.na(BMI)) %>%
    dplyr::mutate(dplyr::across(c(Hba1c, Age, BMI), ~ as.numeric(scale(.x)), .names = "{.col}_z"))
  d$w <- if (weighted) d$n_cells else rep(1, nrow(d))
  full <- lme4::lmer(median_pseudotime ~ Hba1c_z + Age_z + BMI_z + (1 | Study),
                     data = d, weights = w, REML = FALSE)
  sm <- summary(full)$coefficients
  purrr::map_dfr(traits, function(tr) {
    term <- paste0(tr, "_z")
    reduced <- lme4::lmer(as.formula(paste0("median_pseudotime ~ ",
                                            paste0(setdiff(traits, tr), "_z", collapse = " + "),
                                            " + (1 | Study)")),
                          data = d, weights = w, REML = FALSE)
    tibble::tibble(Model = "Joint", Trait = tr, N_donors = nrow(d),
                   N_studies = dplyr::n_distinct(d$Study),
                   Effect_per_SD = sm[term, "Estimate"],
                   CI_low  = sm[term, "Estimate"] - 1.96 * sm[term, "Std. Error"],
                   CI_high = sm[term, "Estimate"] + 1.96 * sm[term, "Std. Error"],
                   P = anova(reduced, full)$`Pr(>Chisq)`[2])
  })
}

# T2D vs ND on donor median pseudotime + (1 | Study)
t2d_shift <- function(d) {
  full <- lme4::lmer(median_pseudotime ~ Condition + (1 | Study), data = d, REML = FALSE)
  null <- lme4::lmer(median_pseudotime ~ 1 + (1 | Study), data = d, REML = FALSE)
  sm <- summary(full)$coefficients
  tibble::tibble(N_ND = sum(d$Condition == "ND"), N_T2D = sum(d$Condition == "T2D"),
                 T2D_effect = sm["ConditionT2D", "Estimate"],
                 CI_low  = sm["ConditionT2D", "Estimate"] - 1.96 * sm["ConditionT2D", "Std. Error"],
                 CI_high = sm["ConditionT2D", "Estimate"] + 1.96 * sm["ConditionT2D", "Std. Error"],
                 P = anova(null, full)$`Pr(>Chisq)`[2])
}

################################################################################
### 5. Adults only: traits (as 4b) and T2D shift (as 4a), per lineage
################################################################################

adult_traits_4d <- purrr::map_dfr(names(lineages), function(lin) {
  d   <- donor_tables %>% dplyr::filter(Lineage == lin, donor_id %in% adult_ids)
  d10 <- d %>% dplyr::filter(n_cells >= 10)
  dplyr::bind_rows(
    dplyr::bind_rows(purrr::map_dfr(traits, ~ single_trait(d, .x)), joint_traits(d)) %>%
      dplyr::mutate(Weighting = "Unweighted"),
    dplyr::bind_rows(purrr::map_dfr(traits, ~ single_trait(d10, .x, weighted = TRUE)),
                     joint_traits(d10, weighted = TRUE)) %>%
      dplyr::mutate(Weighting = ">=10 cells, weighted by n cells")
  ) %>%
    dplyr::mutate(Lineage = lin, .before = 1)
})

adult_t2d_4d <- purrr::map_dfr(names(lineages), function(lin) {
  d <- donor_tables %>% dplyr::filter(Lineage == lin, donor_id %in% adult_ids)
  t2d_shift(d) %>% dplyr::mutate(Lineage = lin, .before = 1)
})

print(adult_traits_4d, n = Inf, width = Inf)
print(adult_t2d_4d, n = Inf, width = Inf)

################################################################################
### 6. Adults only: Lineage 2 subcluster occupancy (as 4c, >= 20 cells)
################################################################################

adult_occupancy_4d <- occupancy_l2 %>%
  dplyr::filter(donor_id %in% adult_ids, n_lineage >= 20, Condition %in% c("ND", "T2D")) %>%
  dplyr::mutate(Condition = factor(Condition, levels = c("ND", "T2D")), Study = factor(Study)) %>%
  dplyr::group_by(subcluster) %>%
  dplyr::group_modify(function(d, key) {
    fit <- glmmTMB::glmmTMB(cbind(n_subcluster, n_other) ~ Condition + (1 | Study),
                            family = glmmTMB::betabinomial(link = "logit"), data = d)
    sm <- summary(fit)$coefficients$cond
    b <- sm["ConditionT2D", "Estimate"]; se <- sm["ConditionT2D", "Std. Error"]
    tibble::tibble(N_ND = dplyr::n_distinct(d$donor_id[d$Condition == "ND"]),
                   N_T2D = dplyr::n_distinct(d$donor_id[d$Condition == "T2D"]),
                   OR = exp(b), CI_low = exp(b - 1.96 * se), CI_high = exp(b + 1.96 * se),
                   P = sm["ConditionT2D", "Pr(>|z|)"])
  }) %>%
  dplyr::ungroup() %>%
  dplyr::mutate(FDR = p.adjust(P, method = "BH"))

print(adult_occupancy_4d, n = Inf, width = Inf)

################################################################################
### 7. Save
################################################################################

dir.create("revision_out", showWarnings = FALSE)

readr::write_tsv(cor_4d,             "revision_out/R2-4d_trait_correlations.tsv")
readr::write_tsv(vif_4d,             "revision_out/R2-4d_VIF.tsv")
readr::write_tsv(adult_traits_4d,    "revision_out/R2-4d_adult_pseudotime_traits.tsv")
readr::write_tsv(adult_t2d_4d,       "revision_out/R2-4d_adult_pseudotime_T2D.tsv")
readr::write_tsv(adult_occupancy_4d, "revision_out/R2-4d_adult_L2_occupancy.tsv")

capture.output(sessionInfo(), file = "revision_out/R2-4d_sessionInfo.txt")

