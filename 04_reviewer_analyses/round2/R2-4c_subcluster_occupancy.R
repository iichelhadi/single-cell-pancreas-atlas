################################################################################
# Reviewer 2, Comment 4c
# File: R2-4c_subcluster_occupancy.R
#
# Donor-level occupancy of every subcluster in Lineages 1-3, T2D vs ND
#   - Beta-binomial mixed model: cbind(n_subcluster, n_other) ~ Condition + (1 | Study)
#   - Primary: >= 20 lineage cells per donor; BH correction within lineage
#   - Sensitivity: >= 10 / 20 / 50 cells, leave-one-study-out (LOSO),
#     leave-one-donor-out (LODO; extends the HPAP104 analysis to all donors)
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
  library(glmmTMB)
  library(ggplot2)
})

set.seed(123)

source("R2-4_donor_ids.R")   # make_metadata(): harmonized donor IDs

lineage_files <- c(
  L1 = "/data/scratch/gmsv2524/revision/Figure3_S5/20250805_Lin1.beta.reintegrated.rds",
  L2 = "/data/scratch/gmsv2524/revision/Figure4_S6/lin2.beta.reintegrated.rds",
  L3 = "/data/scratch/gmsv2524/revision/Figure6_S10/20250806_lin3.beta.reintegrated.rds"
)


subcluster_order <- c("L1_C1", "L1_C2", "L1_C3", "L1_C4",
                      "L2_C1", "L2_C2", "L2_C3", "L2_C4", "L2_C5",
                      "L3_C1", "L3_C2", "L3_C3")

################################################################################
### 1. Donor x subcluster count table
################################################################################

make_occupancy_table <- function(obj, lineage_name) {
  
  md <- make_metadata(obj) %>%
    dplyr::transmute(
      donor_id, Study, Condition,
      subcluster = paste0(lineage_name, "_C", as.character(monocle_clusters2))
    )
  
  # each donor belongs to one study and one condition
  donor_check <- md %>%
    dplyr::group_by(donor_id) %>%
    dplyr::summarise(n_study = dplyr::n_distinct(Study),
                     n_condition = dplyr::n_distinct(Condition), .groups = "drop")
  stopifnot(all(donor_check$n_study == 1), all(donor_check$n_condition == 1))
  
  donor_totals   <- md %>% dplyr::count(donor_id, Study, Condition, name = "n_lineage")
  cluster_counts <- md %>% dplyr::count(donor_id, Study, Condition, subcluster, name = "n_subcluster")
  
  donor_totals %>%
    tidyr::crossing(subcluster = sort(unique(md$subcluster))) %>%
    dplyr::left_join(cluster_counts, by = c("donor_id", "Study", "Condition", "subcluster")) %>%
    dplyr::mutate(
      n_subcluster = tidyr::replace_na(n_subcluster, 0L),
      n_other      = n_lineage - n_subcluster,
      occupancy    = n_subcluster / n_lineage,
      lineage      = lineage_name
    )
}

occupancy_all <- purrr::map_dfr(names(lineage_files), function(lin) {
  obj <- readRDS(lineage_files[[lin]])
  out <- make_occupancy_table(obj, lin)
  rm(obj); gc()
  out
})

occupancy_all %>%
  dplyr::group_by(lineage, subcluster) %>%
  dplyr::summarise(n_donors = dplyr::n_distinct(donor_id),
                   total_cells = sum(n_subcluster),
                   median_occupancy = median(occupancy), .groups = "drop") %>%
  print()

################################################################################
### 2. Beta-binomial mixed model
################################################################################

fit_occupancy <- function(d) {
  
  d <- d %>%
    dplyr::mutate(Condition = factor(Condition, levels = c("ND", "T2D")),
                  Study = factor(Study))
  
  if (dplyr::n_distinct(d$Condition) < 2 || dplyr::n_distinct(d$Study) < 2) return(NULL)
  
  fit <- tryCatch(
    glmmTMB::glmmTMB(cbind(n_subcluster, n_other) ~ Condition + (1 | Study),
                     family = glmmTMB::betabinomial(link = "logit"), data = d),
    error = function(e) NULL
  )
  if (is.null(fit)) return(NULL)
  
  sm <- summary(fit)$coefficients$cond
  if (!"ConditionT2D" %in% rownames(sm)) return(NULL)
  
  beta <- sm["ConditionT2D", "Estimate"]
  se   <- sm["ConditionT2D", "Std. Error"]
  
  tibble::tibble(
    n_donors  = dplyr::n_distinct(d$donor_id),
    n_ND      = dplyr::n_distinct(d$donor_id[d$Condition == "ND"]),
    n_T2D     = dplyr::n_distinct(d$donor_id[d$Condition == "T2D"]),
    n_studies = dplyr::n_distinct(d$Study),
    OR        = exp(beta),
    CI_low    = exp(beta - 1.96 * se),
    CI_high   = exp(beta + 1.96 * se),
    P         = sm["ConditionT2D", "Pr(>|z|)"]
  )
}

filter_donors <- function(dat, min_cells) {
  dat %>% dplyr::filter(Condition %in% c("ND", "T2D"), n_lineage >= min_cells)
}

################################################################################
### 3. Primary analysis (>= 20 cells) and minimum-cell sensitivity (10 / 20 / 50)
################################################################################

threshold_results_4c <- purrr::map_dfr(c(10, 20, 50), function(thr) {
  occupancy_all %>%
    dplyr::group_by(lineage, subcluster) %>%
    dplyr::group_modify(~ fit_occupancy(filter_donors(.x, thr))) %>%
    dplyr::ungroup() %>%
    dplyr::mutate(min_cells = thr)
}) %>%
  dplyr::group_by(lineage, min_cells) %>%
  dplyr::mutate(FDR = p.adjust(P, method = "BH")) %>%   # BH within lineage
  dplyr::ungroup() %>%
  dplyr::arrange(lineage, subcluster, min_cells)

primary_4c <- threshold_results_4c %>% dplyr::filter(min_cells == 20)

print(primary_4c, n = Inf, width = Inf)
print(threshold_results_4c, n = Inf, width = Inf)

################################################################################
### 4. Leave-one-study-out (LOSO) and leave-one-donor-out (LODO), >= 20 cells
################################################################################

run_leave_out <- function(dat, by, min_cells = 20) {
  
  d0 <- filter_donors(dat, min_cells)
  units <- sort(unique(d0[[by]]))
  
  purrr::map_dfr(units, function(u) {
    res <- fit_occupancy(d0[d0[[by]] != u, ])
    if (is.null(res)) return(NULL)
    res %>% dplyr::mutate(removed = u, .before = 1)
  })
}

summarise_leave_out <- function(res) {
  res %>%
    dplyr::group_by(lineage, subcluster) %>%
    dplyr::summarise(
      n_runs             = dplyr::n(),
      OR_min             = min(OR),
      OR_max             = max(OR),
      P_max              = max(P),
      all_same_direction = all(OR > 1) | all(OR < 1),
      all_P_lt_0.05      = all(P < 0.05),
      .groups = "drop"
    )
}

loso_4c <- occupancy_all %>%
  dplyr::group_by(lineage, subcluster) %>%
  dplyr::group_modify(~ run_leave_out(.x, by = "Study")) %>%
  dplyr::ungroup()

lodo_4c <- occupancy_all %>%
  dplyr::group_by(lineage, subcluster) %>%
  dplyr::group_modify(~ run_leave_out(.x, by = "donor_id")) %>%
  dplyr::ungroup()

loso_summary_4c <- summarise_leave_out(loso_4c)
lodo_summary_4c <- summarise_leave_out(lodo_4c)

print(loso_summary_4c, n = Inf, width = Inf)
print(lodo_summary_4c, n = Inf, width = Inf)

################################################################################
### 5. Forest plot (primary, >= 20 cells)
################################################################################

p_4c <- primary_4c %>%
  dplyr::mutate(
    lineage    = factor(lineage, levels = c("L1", "L2", "L3"),
                        labels = c("Lineage 1", "Lineage 2", "Lineage 3")),
    subcluster = factor(subcluster, levels = rev(subcluster_order)),
    sig_label  = dplyr::case_when(FDR < 0.001 ~ "***", FDR < 0.01 ~ "**",
                                  FDR < 0.05 ~ "*", TRUE ~ "")
  ) %>%
  ggplot(aes(x = OR, y = subcluster)) +
  geom_vline(xintercept = 1, linetype = "dashed", linewidth = 0.5) +
  geom_errorbarh(aes(xmin = CI_low, xmax = CI_high), height = 0.18, linewidth = 0.6) +
  geom_point(size = 2.8) +
  geom_text(aes(x = CI_high * 1.12, label = sig_label), hjust = 0, size = 4) +
  facet_grid(lineage ~ ., scales = "free_y", space = "free_y") +
  scale_x_log10(breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10)) +
  labs(x = "Odds ratio for T2D vs ND", y = NULL) +
  theme_classic(base_size = 12) +
  theme(axis.title.x = element_text(face = "bold"),
        strip.text.y = element_text(face = "bold", angle = 0),
        strip.background = element_blank(),
        panel.spacing.y = unit(0.8, "lines")) +
  coord_cartesian(clip = "off")

p_4c

################################################################################
### 6. Robustness heatmap (thresholds, LOSO, LODO)
################################################################################

status_from_summary <- function(s, label) {
  s %>%
    dplyr::mutate(
      Analysis = label,
      status = dplyr::case_when(
        all_P_lt_0.05 & OR_min > 1      ~ "Sig enriched",
        all_P_lt_0.05 & OR_max < 1      ~ "Sig depleted",
        all_same_direction & OR_min > 1 ~ "NS enriched",
        all_same_direction & OR_max < 1 ~ "NS depleted",
        TRUE                            ~ "Mixed"
      )
    ) %>%
    dplyr::select(lineage, subcluster, Analysis, status)
}

heat_4c <- dplyr::bind_rows(
  threshold_results_4c %>%
    dplyr::mutate(
      Analysis = paste0(">=", min_cells, " cells"),
      status = dplyr::case_when(
        FDR < 0.05 & OR > 1 ~ "Sig enriched",
        FDR < 0.05 & OR < 1 ~ "Sig depleted",
        OR > 1              ~ "NS enriched",
        TRUE                ~ "NS depleted"
      )
    ) %>%
    dplyr::select(lineage, subcluster, Analysis, status),
  status_from_summary(loso_summary_4c, "LOSO"),
  status_from_summary(lodo_summary_4c, "LODO")
) %>%
  dplyr::mutate(
    Analysis   = factor(Analysis, levels = c(">=10 cells", ">=20 cells", ">=50 cells", "LOSO", "LODO")),
    subcluster = factor(subcluster, levels = rev(subcluster_order))
  )

p_4c_heat <- ggplot(heat_4c, aes(x = Analysis, y = subcluster, fill = status)) +
  geom_tile(colour = "white", linewidth = 0.5) +
  facet_grid(lineage ~ ., scales = "free_y", space = "free_y") +
  labs(x = NULL, y = NULL, fill = "Result") +
  theme_classic(base_size = 12) +
  theme(axis.text.x = element_text(angle = 45, hjust = 1),
        strip.text.y = element_text(face = "bold", angle = 0),
        strip.background = element_blank())

p_4c_heat

################################################################################
### 7. Save
################################################################################

dir.create("revision_out", showWarnings = FALSE)

readr::write_tsv(occupancy_all,        "revision_out/R2-4c_donor_subcluster_counts.tsv")
readr::write_tsv(threshold_results_4c, "revision_out/R2-4c_occupancy_thresholds.tsv")
readr::write_tsv(loso_4c,              "revision_out/R2-4c_occupancy_LOSO.tsv")
readr::write_tsv(lodo_4c,              "revision_out/R2-4c_occupancy_LODO.tsv")

ggsave("revision_out/R2-4c_occupancy_forest.pdf",  p_4c,      width = 7, height = 7)
ggsave("revision_out/R2-4c_robustness_heatmap.pdf", p_4c_heat, width = 7, height = 7)

capture.output(sessionInfo(), file = "revision_out/R2-4c_sessionInfo.txt")
