################################################################################
# Reviewer 2, Comment 3 — exocrine signal in L2_C5 (HPAP, SoupX-corrected)
# File: R2-3_exocrine_signal_HPAP.R
#
# 1. PRSS1 / CPA1 / REG1A detection in L2_C5 vs other beta, alpha, delta,
#    ductal and PP cells from the same HPAP donors (Figure R2)
# 2. Donor-level L2_C5 occupancy vs acinar-cell fraction (Figure R3),
#    leave-one-donor-out, ND vs T2D
# 3. Donor-level L2_C5 occupancy vs islet isolation purity
#
# Inputs:
#   - lin2.beta.reintegrated.rds
#   - labelled atlas object with assigned_label (output of 03_label_clusters.R)
#   - Donor_Summary_217.xlsx (HPAP Donor Summary, downloaded from PANC-DB)
################################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
  library(ggplot2)
  library(ggrepel)
  library(readxl)
})

set.seed(123)

lin2 <- readRDS("/data/scratch/gmsv2524/revision/Figure4_S6/lin2.beta.reintegrated.rds")
merged_seurat <- readRDS("/data/scratch/gmsv2524/revision/Figure_1_S1_S2/scRNA_integrated_harmony_classified.rds")   # labelled atlas (assigned_label)

################################################################################
### 1. L2_C5 cells and donors in HPAP
################################################################################

lin2@meta.data %>%
  dplyr::filter(monocle_clusters2 == "5") %>%
  dplyr::count(Study, sort = TRUE) %>%
  dplyr::mutate(
    pct = round(100 * n / sum(n), 1)
  )

hpap_l2c5_donors <- lin2@meta.data %>%
  dplyr::filter(
    monocle_clusters2 == "5",
    Study == "HPAP"
  ) %>%
  dplyr::pull(orig.ident) %>%
  unique()

hpap_l2c5_donors
length(hpap_l2c5_donors)   # 13

hpap_l2c5_cells <- colnames(lin2)[
  lin2$monocle_clusters2 == "5" &
    lin2$Study == "HPAP"
]

length(hpap_l2c5_cells)    # 315

################################################################################
### 2. Exocrine markers in L2_C5 vs other cells from the same donors (Fig R2)
################################################################################

hpap_compare <- subset(
  merged_seurat,
  subset =
    orig.ident %in% hpap_l2c5_donors &
    assigned_label %in% c(
      "Beta",
      "Alpha",
      "Delta",
      "Pancreatic Polypeptide",
      "Ductal"
    )
)

hpap_compare$comparison_group <- as.character(hpap_compare$assigned_label)

hpap_compare$comparison_group[
  colnames(hpap_compare) %in% hpap_l2c5_cells
] <- "L2_C5"

# Remaining beta cells
hpap_compare$comparison_group[
  hpap_compare$assigned_label == "Beta" &
    !(colnames(hpap_compare) %in% hpap_l2c5_cells)
] <- "Other_Beta"

table(hpap_compare$comparison_group)   # L2_C5 should be 315

DefaultAssay(hpap_compare) <- "RNA"

expr2 <- FetchData(
  hpap_compare,
  vars = c("comparison_group", "PRSS1", "CPA1", "REG1A"),
  slot = "data"
)

summary_exo2 <- expr2 %>%
  dplyr::group_by(comparison_group) %>%
  dplyr::summarise(
    PRSS1_pct = mean(PRSS1 > 0) * 100,
    PRSS1_avg = mean(PRSS1),
    CPA1_pct  = mean(CPA1 > 0) * 100,
    CPA1_avg  = mean(CPA1),
    REG1A_pct = mean(REG1A > 0) * 100,
    REG1A_avg = mean(REG1A),
    n_cells = dplyr::n()
  )

summary_exo2

# Figure R2
plot_obj <- subset(
  hpap_compare,
  subset = comparison_group %in% c(
    "L2_C5",
    "Other_Beta",
    "Alpha",
    "Delta"
  )
)

plot_obj$comparison_group <- factor(
  plot_obj$comparison_group,
  levels = c("L2_C5", "Other_Beta", "Alpha", "Delta")
)

p_r2 <- DotPlot(
  plot_obj,
  features = c("PRSS1", "CPA1", "REG1A"),
  group.by = "comparison_group"
) +
  RotatedAxis()

################################################################################
### 3. L2_C5 occupancy per HPAP donor
### denominator = all Lineage 2 cells from that donor
################################################################################

hpap_l2_occupancy <- lin2@meta.data %>%
  filter(Study == "HPAP") %>%
  group_by(orig.ident) %>%
  summarise(
    n_L2 = n(),
    n_L2C5 = sum(monocle_clusters2 == "5"),
    L2C5_occupancy = n_L2C5 / n_L2,
    Condition = first(Condition),
    .groups = "drop"
  ) %>%
  rename(donor_id = orig.ident)

################################################################################
### 4. Acinar fraction per HPAP donor
### denominator = all atlas cells from that donor
################################################################################

hpap_acinar_fraction <- merged_seurat@meta.data %>%
  filter(study == "HPAP") %>%
  group_by(orig.ident) %>%
  summarise(
    n_total = n(),
    n_acinar = sum(assigned_label == "Acinar"),
    acinar_fraction = n_acinar / n_total,
    .groups = "drop"
  ) %>%
  rename(donor_id = orig.ident)

hpap_donor_analysis <- hpap_l2_occupancy %>%
  left_join(hpap_acinar_fraction, by = "donor_id")

hpap_donor_analysis %>%
  arrange(desc(L2C5_occupancy)) %>%
  print(n = 37)

################################################################################
### 5. Occupancy vs acinar fraction at different minimum Lineage 2 cell counts
################################################################################

thresholds <- c(20, 50, 100)

cor_results <- lapply(thresholds, function(th) {
  
  dat <- hpap_donor_analysis %>%
    filter(n_L2 >= th)
  
  test <- cor.test(
    dat$L2C5_occupancy,
    dat$acinar_fraction,
    method = "spearman",
    exact = FALSE
  )
  
  data.frame(
    min_L2_cells = th,
    n_donors = nrow(dat),
    rho = unname(test$estimate),
    p_value = test$p.value
  )
}) %>%
  bind_rows()

cor_results

################################################################################
### 6. Donors with >= 50 Lineage 2 cells: ND vs T2D
################################################################################

dat50 <- hpap_donor_analysis %>%
  filter(n_L2 >= 50)

nrow(dat50)                                          # 20
sum(hpap_l2c5_donors %in% dat50$donor_id)            # 11 of 13 L2_C5 donors

dat50 %>%
  group_by(Condition) %>%
  summarise(
    n_donors = n(),
    median_L2C5 = median(L2C5_occupancy),
    median_acinar = median(acinar_fraction),
    .groups = "drop"
  )

wilcox.test(acinar_fraction ~ Condition, data = dat50, exact = FALSE)
wilcox.test(L2C5_occupancy ~ Condition, data = dat50, exact = FALSE)

################################################################################
### 7. Leave-one-donor-out
################################################################################

loo_results <- lapply(dat50$donor_id, function(d) {
  
  tmp <- dat50 %>%
    filter(donor_id != d)
  
  test <- cor.test(
    tmp$L2C5_occupancy,
    tmp$acinar_fraction,
    method = "spearman",
    exact = FALSE
  )
  
  data.frame(
    excluded_donor = d,
    n_donors = nrow(tmp),
    rho = unname(test$estimate),
    p_value = test$p.value
  )
}) %>%
  bind_rows()

loo_results %>%
  arrange(p_value)
## Across every leave-one-donor-out analysis, the correlation remains positive
## (rho 0.42-0.60), although significance varies because only 19 donors remain.

################################################################################
### 8. Figure R3
################################################################################

plot_dat <- dat50 %>%
  mutate(
    acinar_percent = acinar_fraction * 100,
    L2C5_percent = L2C5_occupancy * 100
  )

cor_test <- cor.test(
  plot_dat$acinar_fraction,
  plot_dat$L2C5_occupancy,
  method = "spearman",
  exact = FALSE
)

rho <- unname(cor_test$estimate)
pval <- cor_test$p.value

p_acinar <- ggplot(
  plot_dat,
  aes(
    x = acinar_percent,
    y = L2C5_percent,
    shape = Condition
  )
) +
  geom_point(size = 3) +
  geom_smooth(
    method = "lm",
    se = FALSE,
    linewidth = 0.7,
    aes(group = 1)
  ) +
  geom_text_repel(
    aes(label = donor_id),
    size = 3,
    max.overlaps = Inf
  ) +
  annotate(
    "text",
    x = Inf,
    y = Inf,
    hjust = 1.1,
    vjust = 1.3,
    label = sprintf(
      "Spearman rho = %.2f\nP = %.3f\nn = %d donors",
      rho, pval, nrow(plot_dat)
    ),
    size = 3.5
  ) +
  labs(
    x = "Acinar cells (% of donor cells)",
    y = "L2_C5 cells (% of Lineage 2 cells)",
    shape = "Condition"
  ) +
  theme_classic(base_size = 12)

p_acinar

################################################################################
### 9. Isolation purity (HPAP Donor Summary, sheet islet_quality_yield)
### donor purity = yield-weighted mean purity across isolation fractions
################################################################################

purity <- readxl::read_excel("Donor_Summary_217.xlsx", sheet = "islet_quality_yield") %>%
  group_by(donor_ID) %>%
  summarise(purity = sum(percent * yield) / sum(yield), .groups = "drop") %>%
  mutate(donor_id = gsub("-", "", donor_ID))   # HPAP-070 -> HPAP070

dat50 <- dat50 %>% left_join(purity, by = "donor_id")
sum(!is.na(dat50$purity))                       # 20

cor.test(dat50$purity, dat50$L2C5_occupancy, method = "spearman", exact = FALSE)    # rho -0.25, P 0.28
cor.test(dat50$purity, dat50$acinar_fraction, method = "spearman", exact = FALSE)   # rho -0.52, P 0.020
wilcox.test(purity ~ Condition, data = dat50, exact = FALSE)                        # P 0.095

dat50 %>% group_by(Condition) %>% summarise(n = n(), median_purity = median(purity))

################################################################################
### 10. Same-donor check: exocrine detection per donor and cell group
###     (L2_C5 cells are concentrated in HPAP070 and HPAP109)
################################################################################

hpap_compare$donor_id <- hpap_compare$orig.ident

per_donor_exo <- FetchData(hpap_compare,
                           vars = c("donor_id", "comparison_group", "PRSS1", "CPA1", "REG1A"),
                           slot = "data") %>%
  dplyr::filter(comparison_group %in% c("L2_C5", "Other_Beta", "Alpha", "Delta")) %>%
  dplyr::group_by(donor_id, comparison_group) %>%
  dplyr::summarise(n_cells   = dplyr::n(),
                   PRSS1_pct = mean(PRSS1 > 0) * 100,
                   CPA1_pct  = mean(CPA1 > 0) * 100,
                   REG1A_pct = mean(REG1A > 0) * 100,
                   .groups = "drop")

print(per_donor_exo %>% dplyr::filter(donor_id %in% c("HPAP070", "HPAP109")), n = Inf)

################################################################################
### 11. Save (reviewer source data)
################################################################################

dir.create("revision_out", showWarnings = FALSE)
readr::write_tsv(summary_exo2,  "revision_out/R2-3_exocrine_detection_by_group.tsv")
readr::write_tsv(per_donor_exo, "revision_out/R2-3_exocrine_detection_by_donor.tsv")
readr::write_tsv(dat50,         "revision_out/R2-3_HPAP_donor_occupancy_acinar_purity.tsv")
readr::write_tsv(cor_results,   "revision_out/R2-3_occupancy_acinar_thresholds.tsv")
readr::write_tsv(loo_results,   "revision_out/R2-3_occupancy_acinar_LOO.tsv")
ggsave("revision_out/R2-3_FigureR2_exocrine_dotplot.pdf", p_r2, width = 6, height = 3.5)
ggsave("revision_out/R2-3_FigureR3_acinar_vs_L2C5.pdf",  p_acinar, width = 6, height = 5)
writeLines(capture.output(sessionInfo()), "revision_out/R2-3_sessionInfo.txt")

