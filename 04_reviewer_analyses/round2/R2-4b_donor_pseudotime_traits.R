################################################################################
# Reviewer 2, Comment 4b
# File: R2-4b_donor_pseudotime_traits.R
#
# For each lineage (1, 2, 3): donor median pseudotime vs HbA1c, age and BMI
#   - Primary: one trait at a time, donor median ~ trait (per SD) + (1 | Study)
#   - Joint:   donor median ~ HbA1c + Age + BMI + (1 | Study)  (as suggested)
#   - Sensitivity: >= 10 and >= 20 cells per donor, donor mean,
#                  weighting by sqrt(n cells)
#   - Joint model also fitted as specified by the reviewer: weighted by n cells,
#     >= 10 cells per donor (plus sqrt(n cells) weighting)
#
# Inputs:
#   - 20250805_Lin1.beta.reintegrated.rds
#   - lin2.beta.reintegrated.rds
#   - 20250806_lin3.beta.reintegrated.rds
#   - R2-4_donor_ids.R (+ revision_out/GSE81608.csv, revision_out/GSE153855.csv)
################################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(lme4)
  library(ggplot2)
  library(patchwork)
})

set.seed(123)

source("R2-4_donor_ids.R")   # make_metadata(): harmonized donor IDs

################################################################################
### 0. Configuration (same pseudotime columns as R2-4a)
################################################################################

lineages <- list(
  L1 = list(file = "/data/scratch/gmsv2524/revision/Figure3_S5/20250805_Lin1.beta.reintegrated.rds", pt = "Lineage_1"),
  L2 = list(file = "/data/scratch/gmsv2524/revision/Figure4_S6/lin2.beta.reintegrated.rds",          pt = "Lineage_2"),
  L3 = list(file = "/data/scratch/gmsv2524/revision/Figure6_S10/20250806_lin3.beta.reintegrated.rds", pt = "Lineage3")
)

traits <- c("Hba1c", "Age", "BMI")

################################################################################
### 1. Donor-level table per lineage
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

################################################################################
### 2. Models
################################################################################

# weighted: FALSE (none), TRUE / "sqrt" (sqrt n cells), "n" (n cells)
fit_lmer <- function(form, dat, weighted) {
  dat$w <- switch(as.character(weighted),
                  "FALSE" = rep(1, nrow(dat)),
                  "TRUE"  = sqrt(dat$n_cells),
                  "sqrt"  = sqrt(dat$n_cells),
                  "n"     = dat$n_cells)
  lme4::lmer(form, data = dat, weights = w, REML = FALSE)
}

# One trait at a time, trait scaled to SD units
run_trait_model <- function(data, trait, outcome = "median_pseudotime",
                            min_cells = 1, weighted = FALSE) {
  
  dat <- data %>%
    dplyr::filter(n_cells >= min_cells,
                  !is.na(.data[[trait]]),
                  !is.na(.data[[outcome]]))
  
  dat$trait_z <- as.numeric(scale(dat[[trait]]))
  
  fit  <- fit_lmer(as.formula(paste0(outcome, " ~ trait_z + (1 | Study)")), dat, weighted)
  null <- fit_lmer(as.formula(paste0(outcome, " ~ 1 + (1 | Study)")), dat, weighted)
  
  sm  <- summary(fit)$coefficients
  lrt <- anova(null, fit)
  
  tibble::tibble(
    Trait         = trait,
    Outcome       = outcome,
    Min_cells     = min_cells,
    Weighted      = as.character(weighted),
    N_donors      = nrow(dat),
    N_studies     = dplyr::n_distinct(dat$Study),
    Effect_per_SD = sm["trait_z", "Estimate"],
    CI_low        = sm["trait_z", "Estimate"] - 1.96 * sm["trait_z", "Std. Error"],
    CI_high       = sm["trait_z", "Estimate"] + 1.96 * sm["trait_z", "Std. Error"],
    P             = lrt$`Pr(>Chisq)`[2]
  )
}

# Joint model: HbA1c + Age + BMI, donors with all three traits
run_joint_model <- function(data, min_cells = 1, weighted = FALSE) {
  
  dat <- data %>%
    dplyr::filter(n_cells >= min_cells,
                  !is.na(Hba1c), !is.na(Age), !is.na(BMI)) %>%
    dplyr::mutate(dplyr::across(c(Hba1c, Age, BMI), ~ as.numeric(scale(.x)),
                                .names = "{.col}_z"))
  
  full <- fit_lmer(median_pseudotime ~ Hba1c_z + Age_z + BMI_z + (1 | Study),
                   dat, weighted)
  
  dplyr::bind_rows(lapply(traits, function(tr) {
    
    reduced <- fit_lmer(as.formula(paste0("median_pseudotime ~ ",
                                          paste0(setdiff(traits, tr), "_z", collapse = " + "),
                                          " + (1 | Study)")), dat, weighted)
    lrt <- anova(reduced, full)
    sm  <- summary(full)$coefficients
    term <- paste0(tr, "_z")
    
    tibble::tibble(
      Trait         = tr,
      Outcome       = "median_pseudotime",
      Min_cells     = min_cells,
      Weighted      = as.character(weighted),
      N_donors      = nrow(dat),
      N_studies     = dplyr::n_distinct(dat$Study),
      Effect_per_SD = sm[term, "Estimate"],
      CI_low        = sm[term, "Estimate"] - 1.96 * sm[term, "Std. Error"],
      CI_high       = sm[term, "Estimate"] + 1.96 * sm[term, "Std. Error"],
      P             = lrt$`Pr(>Chisq)`[2]
    )
  }))
}

################################################################################
### 3. Run for each lineage
################################################################################

results_4b   <- list()
donor_tables <- list()

for (lin in names(lineages)) {
  
  cfg <- lineages[[lin]]
  cat("\n==================== ", lin, " ====================\n")
  
  obj <- readRDS(cfg$file)
  stopifnot(cfg$pt %in% colnames(obj@meta.data))
  
  md <- make_metadata(obj)
  dt <- donor_table(md, cfg$pt)
  donor_tables[[lin]] <- dt %>% dplyr::mutate(Lineage = lin)
  
  cat("Donors:", nrow(dt), "| with HbA1c:", sum(!is.na(dt$Hba1c)),
      "| Age:", sum(!is.na(dt$Age)), "| BMI:", sum(!is.na(dt$BMI)), "\n")
  
  results_4b[[lin]] <- dplyr::bind_rows(
    
    dplyr::bind_rows(lapply(traits, function(tr) run_trait_model(dt, tr))) %>%
      dplyr::mutate(Analysis = "Donor median (primary)"),
    
    dplyr::bind_rows(lapply(traits, function(tr) run_trait_model(dt, tr, min_cells = 10))) %>%
      dplyr::mutate(Analysis = "Donor median, >=10 cells"),
    
    dplyr::bind_rows(lapply(traits, function(tr) run_trait_model(dt, tr, min_cells = 20))) %>%
      dplyr::mutate(Analysis = "Donor median, >=20 cells"),
    
    dplyr::bind_rows(lapply(traits, function(tr) run_trait_model(dt, tr, outcome = "mean_pseudotime"))) %>%
      dplyr::mutate(Analysis = "Donor mean"),
    
    dplyr::bind_rows(lapply(traits, function(tr) run_trait_model(dt, tr, weighted = TRUE))) %>%
      dplyr::mutate(Analysis = "Donor median, sqrt(cell-count) weighted"),
    
    run_joint_model(dt) %>%
      dplyr::mutate(Analysis = "Joint model (HbA1c + Age + BMI)"),
    
    run_joint_model(dt, min_cells = 10, weighted = "n") %>%
      dplyr::mutate(Analysis = "Joint model, >=10 cells, weighted by n cells (reviewer specification)"),
    
    run_joint_model(dt, min_cells = 10, weighted = "sqrt") %>%
      dplyr::mutate(Analysis = "Joint model, >=10 cells, sqrt(cell-count) weighted")
    
  ) %>%
    dplyr::mutate(Lineage = lin, .before = 1)
  
  rm(obj); gc()
}

results_4b   <- dplyr::bind_rows(results_4b)
donor_tables <- dplyr::bind_rows(donor_tables)

results_4b %>%
  dplyr::select(Lineage, Analysis, Trait, N_donors, N_studies,
                Effect_per_SD, CI_low, CI_high, P) %>%
  print(n = Inf, width = Inf)

################################################################################
### 4. Plot: donor median pseudotime vs trait, one row per lineage
################################################################################

primary <- results_4b %>% dplyr::filter(Analysis == "Donor median (primary)")

study_shapes <- c("GSE114297" = 16, "GSE124742" = 17, "GSE148073" = 15,
                  "GSE150724" = 3,  "GSE153855" = 4,  "GSE81608"  = 8,
                  "GSE84133"  = 1,  "GSE98887"  = 2,  "HPAP"      = 5)

make_trait_plot <- function(lin, trait, xlab) {
  
  res <- primary %>% dplyr::filter(Lineage == lin, Trait == trait)
  lab <- sprintf("beta = %.2f, P = %s", res$Effect_per_SD,
                 format.pval(res$P, digits = 2))
  
  donor_tables %>%
    dplyr::filter(Lineage == lin, !is.na(.data[[trait]])) %>%
    ggplot(aes(x = .data[[trait]], y = median_pseudotime, shape = Study)) +
    geom_point(size = 2.5, alpha = 0.8) +
    scale_shape_manual(values = study_shapes, limits = names(study_shapes), drop = FALSE) +
    ggtitle(lab) +
    labs(x = xlab, y = paste(lin, "median pseudotime")) +
    theme_classic(base_size = 12) +
    theme(axis.title = element_text(face = "bold"),
          plot.title = element_text(size = 10, face = "plain"))
}

library(cowplot)

# 9 panels without legends
plot_list <- unlist(lapply(names(lineages), function(lin) {
  list(make_trait_plot(lin, "Hba1c", "HbA1c (%)"),
       make_trait_plot(lin, "Age", "Age (years)"),
       make_trait_plot(lin, "BMI", "BMI (kg/m2)"))
}), recursive = FALSE)

plot_list <- lapply(plot_list, function(p) p + theme(legend.position = "none"))

# One legend with all 9 studies
legend_plot <- ggplot(
  data.frame(Study = factor(names(study_shapes), levels = names(study_shapes)),
             x = seq_along(study_shapes), y = 1),
  aes(x = x, y = y, shape = Study)
) +
  geom_point(size = 2.7) +
  scale_shape_manual(values = study_shapes, breaks = names(study_shapes), drop = FALSE) +
  guides(shape = guide_legend(title = "Study", nrow = 2, byrow = TRUE)) +
  theme_void() +
  theme(legend.position = "bottom")

shared_legend <- cowplot::get_legend(legend_plot)

panels <- cowplot::plot_grid(plotlist = plot_list, ncol = 3, align = "hv", axis = "tb")

p_4b <- cowplot::plot_grid(panels, shared_legend, ncol = 1, rel_heights = c(1, 0.05))

p_4b

################################################################################
### 5. Save
################################################################################

dir.create("revision_out", showWarnings = FALSE)

readr::write_tsv(results_4b,   "revision_out/R2-4b_donor_pseudotime_traits.tsv")
readr::write_tsv(donor_tables, "revision_out/R2-4b_donor_table.tsv")

ggsave("revision_out/R2-4b_donor_pseudotime_traits.pdf", p_4b, width = 12, height = 12)

capture.output(sessionInfo(), file = "revision_out/R2-4b_sessionInfo.txt")

