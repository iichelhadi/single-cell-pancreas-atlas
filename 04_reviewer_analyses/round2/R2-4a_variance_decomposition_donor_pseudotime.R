################################################################################
# Reviewer 2, Comment 4a
# File: R2-4a_variance_decomposition_donor_pseudotime.R
#
# For each lineage (1, 2, 3):
#   1. Variance decomposition (study / donor within study / within donor) of
#      lineage pseudotime, branch pseudotime and module scores
#   2. Donor-level median pseudotime, ND vs T2D (study-adjusted mixed model)
#   3. Minimum-cell sensitivity (>= 1, 10, 20 cells per donor)
#   4. Per-donor pseudotime plot stratified by diabetes status
#
# Module scores:
#   Lineages 1-2: Core, Maturity, ER stress, Exocrine
#   Lineage 3:    Poly-endocrine, Dedifferentiation (identity loss),
#                 Lipotoxic stress (gene sets as in Figure6_FigureS10_clean.R)
#
# Inputs:
#   - 20250805_Lin1.beta.reintegrated.rds
#   - lin2.beta.reintegrated.rds
#   - 20250806_lin3.beta.reintegrated.rds
#   - revision_out/GSE81608.csv, revision_out/GSE153855.csv (SRA run tables)
################################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(lme4)
  library(ggplot2)
  library(ggpubr)
})

set.seed(123)

################################################################################
### 0. Configuration — CHECK the pseudotime column names for Lineages 1 and 3
################################################################################

lineages <- list(
  
  L1 = list(
    file      = "/data/scratch/gmsv2524/revision/Figure3_S5/20250805_Lin1.beta.reintegrated.rds",
    pt_main   = "Lineage_1",                        #! check: colnames(lin1@meta.data)
    pt_branch = c("Lineage1_1", "Lineage1_2"),      #! check
    modules   = "beta"
  ),
  
  L2 = list(
    file      = "/data/scratch/gmsv2524/revision/Figure4_S6/lin2.beta.reintegrated.rds",
    pt_main   = "Lineage_2",
    pt_branch = c("Lineage2_1", "Lineage2_2"),
    modules   = "beta"
  ),
  
  L3 = list(
    file      = "/data/scratch/gmsv2524/revision/Figure6_S10/20250806_lin3.beta.reintegrated.rds",
    pt_main   = "Lineage3",                         #! check (Figure 6 uses Lineage3)
    pt_branch = character(0),                       # single trajectory
    modules   = "lin3"
  )
)

module_sets <- list(
  
  beta = list(
    Core      = c("INS","PDX1","NKX6-1","PCSK1"),
    Maturity  = c("MAFA","G6PC2","IAPP","SLC30A8","ABCC8","UCN3"),
    ER_Stress = c("HSPA5","DDIT3","EIF2AK3","XBP1","ATF4",
                  "HERPUD1","HSP90B1","DNAJC3","EDEM1"),
    Exocrine  = c("REG1B","REG1A","PRSS1","SPINK1","CPA1",
                  "PRSS2","CPB1","AMY2A","CEL","PNLIP","CTRB2")
  ),
  
  lin3 = list(
    Poly_Endocrine    = c("GCG","MAFB","TM4SF4","IRX2","SST","HHEX","RBP4",
                          "PPY","TTR","VGF","PAX6"),
    Dedifferentiation = c("ALDH1A1","ID2","ID3","SOX4","SOX9","HES1",
                          "ONECUT2","KRT19","PROM1","DKK3"),
    Lipotoxic_Stress  = c("HADH","CLU","HSP90AA1","HSP90B1","HSPA5","TXNIP",
                          "DDIT3","ATF4","SREBF1","SREBF2","SCD","FADS1",
                          "FADS2","PLIN2","APOE","ANGPTL4","GDF15","FKBP11")
  )
)

min_cells_thresholds <- c(1, 10, 20)

################################################################################
### 1. Donor annotation tables
################################################################################

ann81608 <- readr::read_csv("/data/scratch/gmsv2524/revision/R1-9__R2-15/revision_out/GSE81608.csv", show_col_types = FALSE) %>%
  dplyr::transmute(sample_name = as.character(Run),
                   annotated_donor = as.character(donor_id)) %>%
  dplyr::filter(!is.na(annotated_donor), annotated_donor != "") %>%
  dplyr::distinct()

ann153855 <- readr::read_csv("/data/scratch/gmsv2524/revision/R1-9__R2-15/revision_out/GSE153855.csv", show_col_types = FALSE) %>%
  dplyr::transmute(sample_name = as.character(Run),
                   annotated_biosample = as.character(BioSample)) %>%
  dplyr::filter(!is.na(annotated_biosample), annotated_biosample != "") %>%
  dplyr::distinct()

# Technical runs -> donor (same mapping as Figure5H_SCENIC_consensus_analysis.R)
run_map <- tibble::tribble(
  ~orig.ident,   ~mapped_id,
  ## GSE148073
  "SRR11477627", "GSE148073::SAMN14534753",
  "SRR11477628", "GSE148073::SAMN14534753",
  "SRR11477629", "GSE148073::SAMN14534752",
  "SRR11477630", "GSE148073::SAMN14534751",
  "SRR11477631", "GSE148073::SAMN14534750",
  "SRR11477632", "GSE148073::SAMN14534749",
  "SRR11477633", "GSE148073::SAMN14534748",
  "SRR11477634", "GSE148073::SAMN14534748",
  "SRR11477635", "GSE148073::SAMN14534747",
  "SRR11477636", "GSE148073::SAMN14534747",
  "SRR11477637", "GSE148073::SAMN14534747",
  "SRR11477638", "GSE148073::SAMN14534746",
  "SRR11477639", "GSE148073::SAMN14534746",
  "SRR11477640", "GSE148073::SAMN14534745",
  "SRR11477641", "GSE148073::SAMN14534745",
  "SRR11477642", "GSE148073::SAMN14534744",
  "SRR11477643", "GSE148073::SAMN14534744",
  "SRR11477644", "GSE148073::SAMN14534744",
  "SRR11477645", "GSE148073::SAMN14534744",
  "SRR11477646", "GSE148073::SAMN14534744",
  "SRR11477647", "GSE148073::SAMN14534744",
  "SRR11477648", "GSE148073::SAMN14534743",
  "SRR11477649", "GSE148073::SAMN14534743",
  "SRR11477650", "GSE148073::SAMN14534743",
  "SRR11477651", "GSE148073::SAMN14534742",
  "SRR11477652", "GSE148073::SAMN14534742",
  "SRR11477653", "GSE148073::SAMN14534741",
  "SRR11477654", "GSE148073::SAMN14534741",
  "SRR11477655", "GSE148073::SAMN14534741",
  "SRR11477656", "GSE148073::SAMN14534741",
  "SRR11477657", "GSE148073::SAMN14534740",
  "SRR11477658", "GSE148073::SAMN14534740",
  ## GSE150724
  "SRR11804772", "GSE150724::SAMN11633049",
  "SRR11804773", "GSE150724::SAMN11633049",
  "SRR11804774", "GSE150724::SAMN11963659",
  "SRR11804775", "GSE150724::SAMN11963659",
  "SRR11804776", "GSE150724::SAMN12227196",
  "SRR11804777", "GSE150724::SAMN12227196",
  ## GSE84133
  "SRR3879601",  "GSE84133::SAMN05379702",
  "SRR3879602",  "GSE84133::SAMN05379702",
  "SRR3879603",  "GSE84133::SAMN05379702",
  "SRR3879604",  "GSE84133::SAMN05379703",
  "SRR3879605",  "GSE84133::SAMN05379703",
  "SRR3879606",  "GSE84133::SAMN05379703",
  "SRR3879607",  "GSE84133::SAMN05379704",
  "SRR3879608",  "GSE84133::SAMN05379704",
  "SRR3879609",  "GSE84133::SAMN05379704",
  "SRR3879610",  "GSE84133::SAMN05379704",
  "SRR3879611",  "GSE84133::SAMN05379705",
  "SRR3879612",  "GSE84133::SAMN05379705",
  "SRR3879613",  "GSE84133::SAMN05379705"
)

# Studies without donor identifiers: donors defined by metadata signature
fallback_studies <- c("GSE98887", "GSE124742", "EMTAB5061", "GSE86469", "GSE81547")

signature_value <- function(x) {
  x <- as.character(x)
  x[is.na(x) | x == ""] <- "NA"
  x
}

################################################################################
### 2. Function: cell metadata with harmonized donor IDs
################################################################################

make_metadata <- function(obj) {
  
  md <- obj@meta.data %>%
    tibble::rownames_to_column("cell_id") %>%
    dplyr::mutate(
      orig.ident  = as.character(orig.ident),
      sample_name = as.character(sample_name),
      Study       = as.character(Study),
      Condition   = as.character(Condition)
    ) %>%
    dplyr::left_join(ann81608, by = "sample_name") %>%
    dplyr::left_join(ann153855, by = "sample_name") %>%
    dplyr::left_join(run_map, by = "orig.ident") %>%
    dplyr::mutate(
      donor_signature = paste(
        signature_value(Age), signature_value(BMI), signature_value(Hba1c),
        signature_value(Gender), signature_value(Ethnicity), signature_value(Condition),
        sep = "|"
      ),
      donor_id = dplyr::case_when(
        !is.na(mapped_id)                 ~ mapped_id,
        Study == "GSE81608"               ~ paste0(Study, "::", annotated_donor),
        Study == "GSE153855"              ~ paste0(Study, "::", annotated_biosample),
        Study %in% fallback_studies       ~ paste0(Study, "::metadata::", donor_signature),
        TRUE                              ~ paste0(Study, "::", orig.ident)
      )
    )
  
  stopifnot(nrow(md) == ncol(obj),
            !anyDuplicated(md$cell_id),
            !any(is.na(md$donor_id)),
            !any(grepl("::NA$", md$donor_id)))
  
  md
}

################################################################################
### 3. Function: variance decomposition (study / donor within study / within donor)
### donor_id is prefixed by study, so (1 | Study) + (1 | donor_id) = donor nested in study
################################################################################

variance_decomp <- function(md, var) {
  
  fit <- lme4::lmer(
    reformulate(c("(1 | Study)", "(1 | donor_id)"), response = var),
    data = md,
    REML = TRUE,
    na.action = na.omit
  )
  
  vc <- as.data.frame(VarCorr(fit))
  study_var    <- vc$vcov[vc$grp == "Study"]
  donor_var    <- vc$vcov[vc$grp == "donor_id"]
  residual_var <- vc$vcov[vc$grp == "Residual"]
  total_var    <- study_var + donor_var + residual_var
  
  tibble::tibble(
    Variable         = var,
    N_cells          = sum(!is.na(md[[var]])),
    N_donors         = dplyr::n_distinct(md$donor_id[!is.na(md[[var]])]),
    Study_pct        = 100 * study_var / total_var,
    Donor_pct        = 100 * donor_var / total_var,
    Within_donor_pct = 100 * residual_var / total_var
  )
}

################################################################################
### 4. Function: donor median pseudotime, ND vs T2D, adjusted for study
################################################################################

disease_test <- function(md, pt, thresholds = min_cells_thresholds) {
  
  donor_pt <- md %>%
    dplyr::filter(!is.na(.data[[pt]])) %>%
    dplyr::group_by(donor_id, Study, Condition) %>%
    dplyr::summarise(
      n_cells = dplyr::n(),
      median_pseudotime = median(.data[[pt]]),
      .groups = "drop"
    )
  
  dplyr::bind_rows(lapply(thresholds, function(th) {
    
    d <- donor_pt %>% dplyr::filter(n_cells >= th)
    
    full <- lme4::lmer(median_pseudotime ~ Condition + (1 | Study), data = d, REML = FALSE)
    null <- lme4::lmer(median_pseudotime ~ 1 + (1 | Study), data = d, REML = FALSE)
    cmp  <- anova(null, full)
    ci   <- confint(full, parm = "ConditionT2D", method = "profile")
    
    tibble::tibble(
      Pseudotime  = pt,
      Min_cells   = th,
      N_ND        = sum(d$Condition == "ND"),
      N_T2D       = sum(d$Condition == "T2D"),
      Median_ND   = median(d$median_pseudotime[d$Condition == "ND"]),
      Median_T2D  = median(d$median_pseudotime[d$Condition == "T2D"]),
      T2D_effect  = lme4::fixef(full)[["ConditionT2D"]],
      CI_low      = ci[1],
      CI_high     = ci[2],
      LR_chisq    = cmp$Chisq[2],
      P           = cmp$`Pr(>Chisq)`[2]
    )
  }))
}

################################################################################
### 5. Run for each lineage
################################################################################

variance_results <- list()
disease_results  <- list()
donor_plot_data  <- list()

for (lin in names(lineages)) {
  
  cfg <- lineages[[lin]]
  cat("\n==================== ", lin, " ====================\n")
  
  obj <- readRDS(cfg$file)
  
  pt_cols <- c(cfg$pt_main, cfg$pt_branch)
  stopifnot(all(pt_cols %in% colnames(obj@meta.data)))
  
  ## Module scores
  genes <- module_sets[[cfg$modules]]
  for (m in names(genes)) {
    obj <- AddModuleScore(obj, features = list(genes[[m]]), name = m, assay = "RNA")
    obj@meta.data[[m]] <- obj@meta.data[[paste0(m, "1")]]
  }
  
  md <- make_metadata(obj)
  
  cat("Donors per study:\n")
  print(md %>% dplyr::distinct(Study, donor_id) %>% dplyr::count(Study))
  cat("Donors per condition:\n")
  print(md %>% dplyr::distinct(donor_id, Condition) %>% dplyr::count(Condition))
  
  ## Variance decomposition: pseudotime and module scores
  variance_results[[lin]] <- dplyr::bind_rows(
    lapply(c(pt_cols, names(genes)), function(v) variance_decomp(md, v))
  ) %>%
    dplyr::mutate(Lineage = lin, .before = 1)
  
  ## Donor-level disease test with minimum-cell sensitivity
  disease_results[[lin]] <- dplyr::bind_rows(
    lapply(pt_cols, function(p) disease_test(md, p))
  ) %>%
    dplyr::mutate(Lineage = lin, .before = 1)
  
  ## Per-donor medians for the plot
  donor_plot_data[[lin]] <- dplyr::bind_rows(lapply(pt_cols, function(p) {
    md %>%
      dplyr::filter(!is.na(.data[[p]])) %>%
      dplyr::group_by(donor_id, Study, Condition) %>%
      dplyr::summarise(Median_pseudotime = median(.data[[p]]),
                       n_cells = dplyr::n(), .groups = "drop") %>%
      dplyr::mutate(Lineage = lin, Trajectory = p)
  }))
  
  rm(obj); gc()
}

variance_results <- dplyr::bind_rows(variance_results)
disease_results  <- dplyr::bind_rows(disease_results)
donor_plot_data  <- dplyr::bind_rows(donor_plot_data)

print(variance_results, n = Inf, width = Inf)
print(disease_results,  n = Inf, width = Inf)

################################################################################
### 6. Per-donor pseudotime plot, stratified by diabetes status
################################################################################

p_donor_pt <- donor_plot_data %>%
  dplyr::mutate(Condition = factor(Condition, levels = c("ND", "T2D")),
                Trajectory = factor(Trajectory, levels = unique(Trajectory))) %>%
  ggplot(aes(x = Condition, y = Median_pseudotime, fill = Condition)) +
  geom_boxplot(width = 0.55, outlier.shape = NA, alpha = 0.35) +
  geom_jitter(aes(shape = Study), width = 0.15, size = 2, alpha = 0.8) +
  scale_shape_manual(values = c(16, 17, 15, 3, 4, 8, 1, 2, 5, 6, 0, 7)) +
  facet_wrap(~ Trajectory, nrow = 1, scales = "free_y") +
  labs(x = NULL, y = "Donor median pseudotime") +
  ggpubr::theme_pubr() +
  theme(axis.title.y = element_text(face = "bold", size = 14),
        axis.text    = element_text(face = "bold", size = 12),
        strip.text   = element_text(face = "bold", size = 13),
        legend.title = element_text(face = "bold"))

p_donor_pt

################################################################################
### 7. Save
################################################################################

dir.create("revision_out", showWarnings = FALSE)

readr::write_tsv(variance_results, "revision_out/R2-4a_variance_decomposition.tsv")
readr::write_tsv(disease_results,  "revision_out/R2-4a_donor_pseudotime_T2D.tsv")
readr::write_tsv(donor_plot_data,  "revision_out/R2-4a_donor_median_pseudotime.tsv")

ggsave("revision_out/R2-4a_donor_pseudotime.pdf", p_donor_pt, width = 16, height = 5)

capture.output(sessionInfo(), file = "revision_out/R2-4a_sessionInfo.txt")
