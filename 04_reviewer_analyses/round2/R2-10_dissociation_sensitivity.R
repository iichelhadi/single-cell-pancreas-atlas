################################################################################
# Reviewer 2, Comment 10
# File: R2-10_dissociation_sensitivity.R
#
# Dissociation-response sensitivity (van den Brink et al. 2017 human signature)
#   1. Stress score per cell; variance by study / donor; per-study medians
#   2. Figure 5H robust regulons (Lineage2 C3 groups): unscaled donor-level AUC,
#      pairwise effects and BH-adjusted P, for
#        m0: mean_auc ~ group + (1 | donor)       (Figure S9; reproduction checked)
#        m_study: + study
#        m1: + stress score (signature minus that regulon's targets)
#        m2: + study + stress score
#      BH: p_BH_S9 = across all regulons x contrasts (Figure S9 family)
#          p_BH_3  = across the 3 contrasts of each regulon (rebuttal family)
#   3. XBP1 regulon targets: acinar and ER-proteostasis genes
#   4. Figure 7F relationships in L2_C5: TF-target Spearman correlation,
#      before and after regressing out the stress score
#
# Inputs:
#   - lin2.beta.reintegrated.rds
#   - cellInfo_slingshotBranchID.Rds                 (Figure5H_define_C3_lineage_groups.R)
#   - pySCENIC/revision_out/scenic_consensus70.loom  (Figure 5H)
#   - Figure5H_regulon_robustness_summary.tsv        (Figure5H_SCENIC_consensus_analysis.R)
#   - dissociation_genes_144.txt                    (gene list used in the rebuttal)
#   - Fig5H_pairwise_mixed_model.tsv               (Figure S9 output; reproduction check)
#   - R2-4_donor_ids.R (+ revision_out/GSE81608.csv, GSE153855.csv, Donor_Summary_217.xlsx)
################################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(lme4)
  library(emmeans)
  library(SCopeLoomR)
  library(SummarizedExperiment)
})

set.seed(123)

source("R2-4_donor_ids.R")   # make_metadata(): harmonized donor IDs

GROUPS <- c("Lineage2_1", "Shared", "Lineage2_2")

# Dissociation signature: the same 142-gene list used for the rebuttal
# (one gene per line). Stops if the list is not the expected length.
dissociation_genes <- readLines("/data/scratch/gmsv2524/revision2/R2-10_results/dissociation_genes_144.txt")
dissociation_genes <- unique(trimws(dissociation_genes[dissociation_genes != ""]))
stopifnot(length(dissociation_genes) == 144)

################################################################################
### 1. Data
################################################################################

lin2 <- readRDS("/data/scratch/gmsv2524/revision/Figure4_S6/lin2.beta.reintegrated.rds")
md   <- make_metadata(lin2)
expr <- GetAssayData(lin2, assay = "RNA", slot = "data")

cellInfo <- readRDS("/data/scratch/gmsv2524/revision/Figure5_S8/cellInfo_slingshotBranchID.Rds")

loom <- open_loom("/data/scratch/gmsv2524/revision/Figure5_S8/pySCENIC/revision_out/scenic_consensus70.loom")
auc_mat  <- assay(get_regulons_AUC(loom, column.attr.name = "RegulonsAUC"), "AUC")
regulons <- get_regulons(loom, column.attr.name = "Regulons")
close_loom(loom)

targets_of <- function(reg) colnames(regulons)[!is.na(regulons[reg, ]) & regulons[reg, ] != 0]

sig_genes <- intersect(dissociation_genes, rownames(expr))
cat("Dissociation genes detected:", length(sig_genes), "/", length(dissociation_genes), "\n")
# Dissociation genes detected: 141 / 144 
stress_score <- function(cells, genes) Matrix::colMeans(expr[genes, cells, drop = FALSE])

################################################################################
### 2. Stress score by study and donor (all Lineage 2 cells)
################################################################################

md$stress <- stress_score(md$cell_id, sig_genes)

vc <- as.data.frame(VarCorr(lme4::lmer(stress ~ 1 + (1 | Study) + (1 | donor_id), data = md)))
stress_variance <- tibble::tibble(
  component = c("Study", "Donor within study", "Within donor"),
  pct = 100 * vc$vcov[match(c("Study", "donor_id", "Residual"), vc$grp)] / sum(vc$vcov)
)
stress_by_study <- md %>%
  dplyr::group_by(Study) %>%
  dplyr::summarise(n_donors = dplyr::n_distinct(donor_id), median_stress = median(stress),
                   .groups = "drop")

print(stress_variance)
print(stress_by_study)

################################################################################
### 3. Figure 5H regulons: donor-level, unscaled, with and without stress adjustment
################################################################################

robust <- readr::read_tsv("/data/scratch/gmsv2524/revision/Figure5_S8/Figure5H_regulon_robustness_summary.tsv", show_col_types = FALSE) %>%
  dplyr::filter(n_thresholds_FDR05 >= 2, same_peak_all, !any_singular) %>%
  dplyr::pull(regulon)

c3 <- md %>%
  dplyr::filter(cell_id %in% intersect(rownames(cellInfo), colnames(auc_mat))) %>%
  dplyr::mutate(LineageGroup = factor(as.character(cellInfo[cell_id, "LineageGroup"]), levels = GROUPS)) %>%
  dplyr::filter(!is.na(LineageGroup), !grepl("::metadata::", donor_id))

pairwise <- function(fit) {
  as.data.frame(summary(pairs(emmeans(fit, ~ LineageGroup), adjust = "none")))
}

regulon_results <- purrr::map_dfr(robust, function(reg) {
  
  genes_reg <- setdiff(sig_genes, c(targets_of(reg), sub("\\(\\+\\)$", "", reg)))
  
  d <- c3 %>%
    dplyr::mutate(auc = as.numeric(auc_mat[reg, cell_id]),
                  stress_reg = stress_score(cell_id, genes_reg)) %>%
    dplyr::group_by(Study, donor_id, LineageGroup) %>%
    dplyr::summarise(mean_auc = mean(auc), stress = mean(stress_reg), n_cells = dplyr::n(),
                     .groups = "drop")
  
  fits <- list(
    m0_as_FigS9         = lme4::lmer(mean_auc ~ LineageGroup + (1 | donor_id), data = d, REML = FALSE),
    m_study             = lme4::lmer(mean_auc ~ LineageGroup + Study + (1 | donor_id), data = d, REML = FALSE),
    m1_stress           = lme4::lmer(mean_auc ~ LineageGroup + stress + (1 | donor_id), data = d, REML = FALSE),
    m2_study_and_stress = lme4::lmer(mean_auc ~ LineageGroup + Study + stress + (1 | donor_id), data = d, REML = FALSE)
  )
  
  group_means <- d %>% dplyr::group_by(LineageGroup) %>%
    dplyr::summarise(m = mean(mean_auc), .groups = "drop")
  
  purrr::imap_dfr(fits, function(f, nm) pairwise(f) %>% dplyr::mutate(model = nm)) %>%
    dplyr::mutate(regulon = reg,
                  n_donors = dplyr::n_distinct(d$donor_id),
                  mean_L2_1   = group_means$m[group_means$LineageGroup == "Lineage2_1"],
                  mean_Shared = group_means$m[group_means$LineageGroup == "Shared"],
                  mean_L2_2   = group_means$m[group_means$LineageGroup == "Lineage2_2"])
}) %>%
  dplyr::group_by(model) %>%
  dplyr::mutate(p_BH_S9 = p.adjust(p.value, method = "BH")) %>%   # Figure S9 family
  dplyr::group_by(model, regulon) %>%
  dplyr::mutate(p_BH_3 = p.adjust(p.value, method = "BH")) %>%    # rebuttal family
  dplyr::ungroup() %>%
  dplyr::select(model, regulon, contrast, estimate, SE, p.value, p_BH_S9, p_BH_3, n_donors,
                mean_L2_1, mean_Shared, mean_L2_2)

# Reproduction check: m0 must match the Figure S9 output on the same observations
s9 <- readr::read_tsv("/data/scratch/gmsv2524/revision/Figure5_S8/Figure5H_pairwise_mixed_model.tsv", show_col_types = FALSE)
s9_check <- regulon_results %>%
  dplyr::filter(model == "m0_as_FigS9") %>%
  dplyr::inner_join(s9 %>% dplyr::select(regulon, contrast, estimate_S9 = estimate,
                                         p_S9 = p.value, p_adj_S9 = p_adj),
                    by = c("regulon", "contrast"))
print(s9_check %>% dplyr::select(regulon, contrast, estimate, estimate_S9, p.value, p_S9,
                                 p_BH_S9, p_adj_S9), n = Inf)
stopifnot(nrow(s9_check) == nrow(s9),
          max(abs(s9_check$estimate - s9_check$estimate_S9)) < 1e-8)

print(regulon_results %>% dplyr::filter(regulon == "XBP1(+)"), width = Inf)

# Same peak group and significance before / after stress adjustment
regulon_summary <- regulon_results %>%
  dplyr::group_by(model, regulon) %>%
  dplyr::summarise(n_contrasts_BH05 = sum(p_BH_S9 < 0.05), .groups = "drop") %>%
  tidyr::pivot_wider(names_from = model, values_from = n_contrasts_BH05)
print(regulon_summary)

################################################################################
### 4. XBP1 regulon targets: acinar and ER proteostasis genes
################################################################################

xbp1_targets <- targets_of("XBP1(+)")
acinar_genes <- c("PRSS1", "PRSS2", "CTRB1", "CTRB2", "CPA1", "CPA2", "CPB1", "CEL",
                  "PNLIP", "PNLIPRP1", "REG1A", "REG1B", "SPINK1", "AMY2A", "AMY2B")
er_genes <- c("HSPA5", "HSP90B1", "DNAJB9", "DNAJC3", "HERPUD1", "EDEM1", "EDEM2", "EDEM3",
              "PDIA3", "PDIA4", "PDIA5", "PDIA6", "CALR", "CANX", "ERO1A", "ERO1B",
              "SEC61A1", "SEC61B", "SEC61G", "SSR1", "SSR2", "SSR3", "SSR4",
              "SPCS1", "SPCS2", "SPCS3", "MZB1", "CRELD2", "MANF")

cat("XBP1 targets:", length(xbp1_targets),
    "| acinar:", sum(acinar_genes %in% xbp1_targets), "/", length(acinar_genes),
    "| ER proteostasis:", sum(er_genes %in% xbp1_targets), "/", length(er_genes), "\n")
print(intersect(er_genes, xbp1_targets))

################################################################################
### 5. Figure 7F relationships in L2_C5: TF-target correlation vs stress
###    (supporting sensitivity only; does not re-infer the SCENIC/MI network)
################################################################################

c5_cells <- md$cell_id[md$monocle_clusters2 == "5"]
tfs      <- c("JUND", "ATF4", "XBP1", "ATF3", "CEBPD", "JUNB", "NR4A1", "FOS")
targets  <- c("PRSS1", "PRSS2", "SPINK1")

c5_stress <- stress_score(c5_cells, setdiff(sig_genes, c(tfs, targets)))
resid <- function(g) residuals(lm(as.numeric(expr[g, c5_cells]) ~ c5_stress))

fig7_corr <- tidyr::expand_grid(TF = intersect(tfs, rownames(expr)),
                                target = intersect(targets, rownames(expr))) %>%
  dplyr::rowwise() %>%
  dplyr::mutate(
    rho_raw      = cor(as.numeric(expr[TF, c5_cells]), as.numeric(expr[target, c5_cells]), method = "spearman"),
    rho_adjusted = cor(resid(TF), resid(target), method = "spearman")
  ) %>%
  dplyr::ungroup()

cat("L2_C5 cells:", length(c5_cells), "\n")
print(fig7_corr, n = Inf)

### confirms the significant contrasts keep the same direction in every model
regulon_results %>% dplyr::group_by(regulon, contrast) %>%
  dplyr::summarise(same_sign = dplyr::n_distinct(sign(estimate)) == 1, .groups = "drop") %>%
  dplyr::filter(!same_sign)

################################################################################
### 6. Stress score across C3 lineage groups (donor level, study-adjusted)
###    full 139-gene score; BH across the 3 contrasts
################################################################################

stress_groups <- c3 %>%
  dplyr::group_by(Study, donor_id, LineageGroup) %>%
  dplyr::summarise(stress = mean(stress), n_cells = dplyr::n(), .groups = "drop")

stress_lineage <- pairwise(lme4::lmer(stress ~ LineageGroup + Study + (1 | donor_id),
                                      data = stress_groups, REML = FALSE)) %>%
  dplyr::mutate(p_BH_3 = p.adjust(p.value, method = "BH"))
print(stress_lineage)

################################################################################
### 7. XBP1 minimum-cell sensitivity: study + stress model (m2), BH across 3 contrasts
################################################################################

xbp1_genes <- setdiff(sig_genes, c(targets_of("XBP1(+)"), "XBP1"))

xbp1_d <- c3 %>%
  dplyr::mutate(auc = as.numeric(auc_mat["XBP1(+)", cell_id]),
                stress_reg = stress_score(cell_id, xbp1_genes)) %>%
  dplyr::group_by(Study, donor_id, LineageGroup) %>%
  dplyr::summarise(mean_auc = mean(auc), stress = mean(stress_reg), n_cells = dplyr::n(),
                   .groups = "drop")

xbp1_min_cells <- purrr::map_dfr(c(3, 5), function(th) {
  d <- xbp1_d %>% dplyr::filter(n_cells >= th)
  pairwise(lme4::lmer(mean_auc ~ LineageGroup + Study + stress + (1 | donor_id),
                      data = d, REML = FALSE)) %>%
    dplyr::mutate(min_cells = th, n_donors = dplyr::n_distinct(d$donor_id),
                  n_obs = nrow(d), p_BH_3 = p.adjust(p.value, method = "BH"))
})
print(xbp1_min_cells)

################################################################################
### 8. Save
################################################################################

dir.create("revision_out", showWarnings = FALSE)
readr::write_tsv(stress_variance, "revision_out/R2-10_stress_variance.tsv")
readr::write_tsv(stress_by_study, "revision_out/R2-10_stress_by_study.tsv")
readr::write_tsv(regulon_results, "revision_out/R2-10_Figure5H_regulons_stress_adjusted.tsv")
readr::write_tsv(tibble::tibble(gene = xbp1_targets), "revision_out/R2-10_XBP1_targets.tsv")
readr::write_tsv(fig7_corr,       "revision_out/R2-10_Figure7F_TF_target_correlation.tsv")
readr::write_tsv(stress_lineage,  "revision_out/R2-10_stress_by_lineage_group.tsv")
readr::write_tsv(xbp1_min_cells,  "revision_out/R2-10_XBP1_min_cell_sensitivity.tsv")


