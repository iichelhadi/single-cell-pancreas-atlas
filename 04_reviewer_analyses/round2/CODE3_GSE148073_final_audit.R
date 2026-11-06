################################################################################
# Reviewer 2, CODE-3
# File: CODE3_GSE148073_final_audit.R
#
# GSE148073: sequencing runs (SRR) deposited under the same GEO sample (GSM).
#   1. SRR -> GSM mapping                         -> CODE3_SRR_GSM_mapping.csv
#   2. Redundant cell representations (same GSM + same barcode)
#                                                 -> CODE3_redundant_cell_ids.csv
#   3. ND/T2D beta/alpha impact                   -> CODE3_ND_T2D_celltype_impact.csv
#   4. Full audit, all cell types x conditions    -> CODE3_all_conditions_impact.csv (Table R7)
#   5. HPAP022 / HPAP026 donor IDs in the Lineage 2 analyses (console check)
#
# Uses existing annotations; no cells are removed and no re-integration is done.
#
# Inputs:
#   - scRNA_integrated_harmony_classified.rds (merged_seurat)
#   - GSE148073_SraRunTable.csv (SRA Run Selector export for GSE148073)
#   - lin2.beta.reintegrated.rds
#   - R2-4_donor_ids.R
################################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(dplyr)
})

merged_seurat <- readRDS(
  "/data/scratch/gmsv2524/revision/Figure_1_S1_S2/scRNA_integrated_harmony_classified.rds"
)

outdir <- "/data/scratch/gmsv2524/revision2"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

################################################################################
### 1. Match sequencing runs (SRR) to deposited GEO samples (GSM)
################################################################################

meta <- merged_seurat@meta.data
gse <- meta[meta$study == "GSE148073", , drop = FALSE]
gse$cell_id <- rownames(gse)
gse$barcode <- sub("^GSE148073_SRR[0-9]+_", "", gse$cell_id)
stopifnot(all(grepl("^SRR[0-9]+$", as.character(gse$sample_name))))

sra <- read.csv(
  file.path(outdir, "GSE148073_SraRunTable.csv"),
  check.names = FALSE,
  stringsAsFactors = FALSE
)
stopifnot(all(c("Run", "GEO_Accession (exp)") %in% names(sra)))
stopifnot(!anyDuplicated(sra$Run))
gse$GSM <- sra[["GEO_Accession (exp)"]][match(gse$sample_name, sra$Run)]
stopifnot(!anyNA(gse$GSM))

run_mapping <- unique(gse[, c("sample_name", "GSM", "Condition")])
run_mapping <- run_mapping[order(run_mapping$GSM, run_mapping$sample_name), ]
write.csv(run_mapping,
          file.path(outdir, "CODE3_SRR_GSM_mapping.csv"), row.names = FALSE)

cat("Sequencing runs:", length(unique(run_mapping$sample_name)),
    "| GSM samples:", length(unique(run_mapping$GSM)), "\n")

################################################################################
### 2. Redundant barcode representations ONLY within the same GSM
###    (identical barcodes in different GSMs are not treated as duplicates)
################################################################################

key <- paste(gse$GSM, gse$barcode, sep = "::")
dup_cells <- gse$cell_id[duplicated(key)]
dup_meta <- meta[dup_cells, , drop = FALSE]

cat("GSE148073 cells:", nrow(gse), "\n")
cat("Redundant representations within GSM:", length(dup_cells), "\n")

write.csv(data.frame(cell_id = dup_cells),
          file.path(outdir, "CODE3_redundant_cell_ids.csv"), row.names = FALSE)

################################################################################
### 3. ND/T2D impact: denominator = cells of the same type and condition
################################################################################

count_cells <- function(m, cell_type, condition) {
  sum(m$assigned_label == cell_type & m$Condition == condition, na.rm = TRUE)
}

ct <- c("Beta", "Alpha")
impact <- expand.grid(cell_type = ct, Condition = c("ND", "T2D"),
                      stringsAsFactors = FALSE)
impact$total_cells <- mapply(count_cells, cell_type = impact$cell_type,
                             condition = impact$Condition,
                             MoreArgs = list(m = meta))
impact$redundant_representations <- mapply(count_cells, cell_type = impact$cell_type,
                                           condition = impact$Condition,
                                           MoreArgs = list(m = dup_meta))

combined <- impact %>%
  group_by(cell_type) %>%
  summarise(Condition = "ND+T2D",
            total_cells = sum(total_cells),
            redundant_representations = sum(redundant_representations),
            .groups = "drop")

impact <- bind_rows(impact, combined) %>%
  mutate(pct_redundant = ifelse(total_cells > 0,
                                round(100 * redundant_representations / total_cells, 2),
                                NA_real_))
print(impact, row.names = FALSE)
write.csv(impact,
          file.path(outdir, "CODE3_ND_T2D_celltype_impact.csv"), row.names = FALSE)

################################################################################
### 4. Full audit: all cell types x all four conditions (Table R7)
################################################################################

all_impact <- expand.grid(
  cell_type = sort(unique(as.character(meta$assigned_label[!is.na(meta$assigned_label)]))),
  Condition = c("ND", "T2D", "AAB", "T1D"),
  stringsAsFactors = FALSE
)
all_impact$total_cells <- mapply(count_cells, cell_type = all_impact$cell_type,
                                 condition = all_impact$Condition,
                                 MoreArgs = list(m = meta))
all_impact$redundant_representations <- mapply(count_cells, cell_type = all_impact$cell_type,
                                               condition = all_impact$Condition,
                                               MoreArgs = list(m = dup_meta))
all_impact$pct_redundant <- ifelse(
  all_impact$total_cells > 0,
  round(100 * all_impact$redundant_representations / all_impact$total_cells, 2),
  NA_real_
)

# keep zero-overlap rows (including T2D) for transparent reporting
all_impact <- all_impact[all_impact$total_cells > 0, ]
all_impact <- all_impact[order(match(all_impact$Condition, c("ND", "T2D", "AAB", "T1D")),
                               all_impact$cell_type), ]
rownames(all_impact) <- NULL
print(all_impact, row.names = FALSE)
write.csv(all_impact,
          file.path(outdir, "CODE3_all_conditions_impact.csv"), row.names = FALSE)

################################################################################
### 5. HPAP022 / HPAP026: one donor ID per donor in the Lineage 2 analyses
###    Expected: 4 sequencing runs -> 2 donor IDs
################################################################################

source("R2-4_donor_ids.R")   # make_metadata(): harmonized donor IDs

lin2 <- readRDS("/data/scratch/gmsv2524/revision/Figure4_S6/lin2.beta.reintegrated.rds")
md2  <- make_metadata(lin2)

target_runs <- c("SRR11477627", "SRR11477628",   # HPAP022
                 "SRR11477633", "SRR11477634")   # HPAP026

hpap_check <- md2 %>%
  filter(orig.ident %in% target_runs) %>%
  count(orig.ident, donor_id, name = "n_cells") %>%
  arrange(donor_id, orig.ident)
print(hpap_check)

cat("Runs:", n_distinct(hpap_check$orig.ident),
    "| donor IDs:", n_distinct(hpap_check$donor_id), "\n")
stopifnot(n_distinct(hpap_check$donor_id) == 2)


sum(colnames(lin2)[!is.na(pt)] %in% dup_cells)

