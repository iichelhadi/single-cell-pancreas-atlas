# CODE-3: final GSE148073 audit for the Nature Communications rebuttal
# Seurat v4.3 compatible. Uses existing annotations; no re-integration.
# Run after loading merged_seurat, or uncomment the readRDS line below.

# merged_seurat <- readRDS(
#   "/data/scratch/gmsv2524/revision/Figure_1_S1_S2/scRNA_integrated_harmony_classified.rds"
# )
stopifnot(exists("merged_seurat"))

outdir <- "/data/scratch/gmsv2524/revision2"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# 1. Match sequencing runs (SRR) to deposited GEO samples (GSM).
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

# 2. Count redundant barcode representations ONLY within the same GSM.
# Identical barcodes in different GSMs are not treated as duplicates.
key <- paste(gse$GSM, gse$barcode, sep = "::")
dup_cells <- gse$cell_id[duplicated(key)]
dup_meta <- meta[dup_cells, , drop = FALSE]

cat("GSE148073 cells:", nrow(gse), "\n")
cat("GSMs:", length(unique(gse$GSM)), "\n")
cat("Redundant representations within GSM:", length(dup_cells), "\n")

# 3. ND/T2D table: correct denominator = cells of same type and condition.
ct <- c("Beta", "Alpha")
conditions <- c("ND", "T2D")
impact <- expand.grid(
  cell_type = ct, Condition = conditions,
  stringsAsFactors = FALSE
)
impact$total_cells <- mapply(function(cell_type, condition) {
  sum(meta$assigned_label == cell_type & meta$Condition == condition,
      na.rm = TRUE)
}, impact$cell_type, impact$Condition)
impact$redundant_representations <- mapply(function(cell_type, condition) {
  sum(dup_meta$assigned_label == cell_type & dup_meta$Condition == condition,
      na.rm = TRUE)
}, impact$cell_type, impact$Condition)
impact$pct_redundant <- ifelse(
  impact$total_cells > 0,
  round(100 * impact$redundant_representations / impact$total_cells, 2),
  NA_real_
)

# ND+T2D combined: never use beta/alpha totals from other conditions.
combined <- do.call(rbind, lapply(ct, function(cell_type) {
  d <- impact[impact$cell_type == cell_type, , drop = FALSE]
  n_total <- sum(d$total_cells)
  n_redundant <- sum(d$redundant_representations)
  data.frame(
    cell_type = cell_type,
    Condition = "ND+T2D",
    total_cells = n_total,
    redundant_representations = n_redundant,
    pct_redundant = if (n_total > 0)
      round(100 * n_redundant / n_total, 2) else NA_real_
  )
}))
impact <- rbind(impact, combined)
print(impact, row.names = FALSE)
write.csv(impact,
          file.path(outdir, "CODE3_ND_T2D_celltype_impact.csv"), row.names = FALSE)

# 4. FULL supplementary audit: all cell types and all four conditions.
# Percentages use the total number of cells of the SAME type and condition
# in the existing atlas (not the entire atlas or just GSE148073).
all_impact <- expand.grid(
  cell_type = sort(unique(as.character(meta$assigned_label[!is.na(meta$assigned_label)]))),
  Condition = c("ND", "T2D", "AAB", "T1D"),
  stringsAsFactors = FALSE
)
all_impact$total_cells <- mapply(function(cell_type, condition) {
  sum(meta$assigned_label == cell_type & meta$Condition == condition,
      na.rm = TRUE)
}, all_impact$cell_type, all_impact$Condition)
all_impact$redundant_representations <- mapply(function(cell_type, condition) {
  sum(dup_meta$assigned_label == cell_type & dup_meta$Condition == condition,
      na.rm = TRUE)
}, all_impact$cell_type, all_impact$Condition)
all_impact$pct_redundant <- ifelse(
  all_impact$total_cells > 0,
  round(100 * all_impact$redundant_representations / all_impact$total_cells, 2),
  NA_real_
)

# Keep zero-overlap rows, including T2D, for transparent reporting.
all_impact <- all_impact[all_impact$total_cells > 0, ]
all_impact <- all_impact[order(
  match(all_impact$Condition, c("ND", "T2D", "AAB", "T1D")),
  all_impact$cell_type
), ]
rownames(all_impact) <- NULL
print(all_impact, row.names = FALSE)
write.csv(all_impact,
          file.path(outdir, "CODE3_all_conditions_impact.csv"), row.names = FALSE)

write.csv(data.frame(cell_id = dup_cells),
          file.path(outdir, "CODE3_redundant_cell_ids.csv"), row.names = FALSE)

# Existing expression-concordance evidence (already computed; no rerun):
# /data/scratch/gmsv2524/revision2/CODE3_matched_vs_mismatched.csv
# Do NOT use earlier graph-based duplicate counts or pct_ND calculations.
# This script does not remove cells or modify downstream analyses.

################################################################################
################################################################################


library(dplyr)

outdir <- "/data/scratch/gmsv2524/revision2"

# 1. Original SRA metadata
sra <- read.csv(
  file.path(outdir, "GSE148073_SraRunTable.csv"),
  check.names = FALSE
)

target_runs <- c(
  "SRR11477627", "SRR11477628",  # HPAP022
  "SRR11477633", "SRR11477634"   # HPAP026
)

run_map <- sra %>%
  filter(Run %in% target_runs) %>%
  transmute(
    Run,
    GSM = `GEO_Accession (exp)`,
    BioSample,
    HPAP = case_when(
      Run %in% target_runs[1:2] ~ "HPAP022",
      Run %in% target_runs[3:4] ~ "HPAP026"
    )
  )

cat("\n=== ORIGINAL SRR → GSM MAPPING ===\n")
print(run_map)

cat("\nSequencing runs:", n_distinct(run_map$Run))
cat("\nGSM samples:", n_distinct(run_map$GSM))
cat("\nBioSamples:", n_distinct(run_map$BioSample), "\n")


# 2. Examine the existing lineage-2 beta-cell object
lin2 <- readRDS(
  "/data/scratch/gmsv2524/revision/Figure4_S6/lin2.beta.reintegrated.rds"
)

md <- lin2@meta.data

target <- md %>%
  filter(
    Study == "GSE148073",
    orig.ident %in% target_runs
  )

cat("\n=== CELLS PER SEQUENCING RUN ===\n")
print(
  target %>%
    count(orig.ident, Condition, name = "n_cells")
)

cat("\n=== DONOR IDs IN SAVED OBJECT ===\n")

if ("donor_id" %in% colnames(target)) {
  
  print(
    target %>%
      distinct(orig.ident, donor_id) %>%
      arrange(orig.ident)
  )
  
  cat("\nUnique donor IDs:",
      n_distinct(target$donor_id), "\n")
  
} else {
  
  cat("No donor_id column in saved lineage-2 object.\n")
  cat("Donor IDs must be checked in the downstream analysis metadata.\n")
}


# 3. Check the donor mapping used in your revision script
# This reproduces the mapping logic, but does NOT prove
# that a completed statistical model used these assignments.

target <- target %>%
  mutate(
    donor_id_as_script = case_when(
      orig.ident %in% target_runs[1:2] ~
        "GSE148073::HPAP022",
      
      orig.ident %in% target_runs[3:4] ~
        "GSE148073::HPAP026"
    )
  )

cat("\n=== DONOR MAPPING IN REVISION SCRIPT ===\n")

print(
  target %>%
    distinct(orig.ident, donor_id_as_script) %>%
    arrange(orig.ident)
)

cat("\nUnique sequencing runs:",
    n_distinct(target$orig.ident))

cat("\nUnique donors after mapping:",
    n_distinct(target$donor_id_as_script), "\n")

#################################################

library(dplyr)

sra <- read.csv(
  "/data/scratch/gmsv2524/revision2/GSE148073_SraRunTable.csv",
  check.names = FALSE
)

# SRR-to-GSM mapping
run_map <- sra %>%
  distinct(Run, GSM = `GEO_Accession (exp)`) %>%
  arrange(GSM, Run)

print(run_map)

cat("\nSequencing runs:", n_distinct(run_map$Run))
cat("\nGSM samples:", n_distinct(run_map$GSM), "\n")



# Requires metadata from revision_figures_script2.R
stopifnot(exists("metadata"))

meta |>
  dplyr::filter(study == "GSE148073") |>
  dplyr::distinct(orig.ident, donor_id) |>
  dplyr::arrange(donor_id, orig.ident) |>
  print()

cat(
  "\nGSE148073 donor IDs:",
  dplyr::n_distinct(
    metadata$donor_id[metadata$Study == "GSE148073"]
  ),
  "\n"
)
