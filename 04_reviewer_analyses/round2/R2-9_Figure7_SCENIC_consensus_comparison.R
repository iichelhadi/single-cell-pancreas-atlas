################################################################################
# Reviewer 2, Comment 9
# File: R2-9_Figure7_SCENIC_consensus_comparison.R
#
# Compares the original single-run L2_C5 SCENIC analysis (Figure 7E/F) with the
# 20-run GRNBoost2 consensus + pySCENIC analysis:
#   1. Rank of the original top regulators in the 70% consensus network
#      (number of inferred targets)
#   2. Recovery of the original exocrine-associated TF-target interactions
#      (Figure 7F) across the 20 GRNBoost2 runs and after pySCENIC motif filtering
#
# Inputs (Figure7_S11/):
#   - L2_C5_regulonTargetsInfo.Rds, L2_C5_regulonAUC.Rds      (original single run)
#   - pySCENIC/L2_C5/revision_out/consensus_grn_70.tsv         (build_consensus_pyscenic_v2.R)
#   - pySCENIC/L2_C5/revision_out/grn_edge_recurrence.tsv
#   - pySCENIC/L2_C5/revision_out/regulons_consensus70.csv     (pyscenic ctx)
################################################################################

suppressPackageStartupMessages({
  # library(data.table)
  library(AUCell)
  library(SCENIC)
})

consensus_dir <- "/data/scratch/gmsv2524/revision/Figure7_S11/pySCENIC/L2_C5/revision_out"

################################################################################
### 1. Original single run: regulon importance score (RIS), as in Figure 7E
################################################################################

targets_old <- data.table::as.data.table(readRDS("/data/scratch/gmsv2524/revision/Figure7_S11/L2_C5_regulonTargetsInfo.Rds"))
auc_old     <- getAUC(readRDS("/data/scratch/gmsv2524/revision/Figure7_S11/L2_C5_regulonAUC.Rds"))

auc_old  <- auc_old[onlyNonDuplicatedExtended(rownames(auc_old)), , drop = FALSE]
tf_names <- sub("_extended$", "", sub(" \\([0-9]+g\\)$", "", rownames(auc_old)))
mean_auc <- tapply(rowMeans(auc_old), tf_names, mean)

mean_nes <- targets_old[TF %in% names(mean_auc),
                        .(meanNES = mean(as.numeric(NES), na.rm = TRUE)), by = TF]

ris <- data.table::data.table(TF = intersect(names(mean_auc), mean_nes$TF))
ris[, meanAUC := mean_auc[TF]]
ris[, meanNES := mean_nes$meanNES[match(TF, mean_nes$TF)]]
ris[, RIS := as.numeric(scale(meanAUC)) + as.numeric(scale(meanNES))]

high_conf <- unique(targets_old[as.character(highConfAnnot) == "TRUE", TF])
important_old <- ris[TF %in% high_conf & RIS > quantile(RIS, 0.8, na.rm = TRUE)][order(-RIS)]

################################################################################
### 2. Rank of original top regulators in the 70% consensus network
################################################################################

grn70 <- data.table::fread(file.path(consensus_dir, "consensus_grn_70.tsv"))

hub_rank <- grn70[, .(n_targets = data.table::uniqueN(target)), by = TF][order(-n_targets)]
hub_rank[, target_rank := .I]

cat("TFs in 70% consensus network:", nrow(hub_rank), "\n")
print(merge(important_old[, .(TF, RIS = round(RIS, 2))],
            hub_rank[, .(TF, n_targets, target_rank)], by = "TF", all.x = TRUE)[order(-RIS)])

################################################################################
### 3. Original Figure 7F exocrine interactions: recurrence and motif support
################################################################################

exocrine_genes <- c("CTRB2", "REG1A", "REG1B", "SPINK1", "PRSS1", "PRSS2")

old_exocrine <- unique(targets_old[gene %in% exocrine_genes & NES >= 1.65, .(TF, gene)])

# recurrence across the 20 GRNBoost2 runs
recurrence <- data.table::fread(file.path(consensus_dir, "grn_edge_recurrence.tsv"))
edges <- merge(old_exocrine, recurrence[, .(TF, gene = target, n_runs_present, freq)],
               by = c("TF", "gene"), all.x = TRUE)
edges[is.na(n_runs_present), `:=`(n_runs_present = 0L, freq = 0)]

# motif-supported (pySCENIC ctx, 70% consensus): TF and target genes per regulon
reg70 <- data.table::fread(file.path(consensus_dir, "regulons_consensus70.csv"), skip = 3, header = FALSE)
extract_genes <- function(x) {
  g <- regmatches(x, gregexpr("'[^']+'(?=,\\s*[-0-9.e]+\\))", x, perl = TRUE))[[1]]
  gsub("'", "", g)
}
motif_edges <- unique(reg70[, .(gene = unique(unlist(lapply(V9, extract_genes)))), by = .(TF = V1)])
edges[, motif_supported := paste(TF, gene) %in% paste(motif_edges$TF, motif_edges$gene)]

cat("Original Figure 7F interactions:", nrow(edges), "\n")
cat("Recovered in >= 70% of runs (>= 14 of 20):", sum(edges$n_runs_present >= 14), "\n")
cat("Recovered in all runs:", sum(edges$freq == 1), "\n")
cat("Retained after motif filtering:", sum(edges$motif_supported), "\n")
print(edges[order(-n_runs_present, TF)])

################################################################################
### 4. Save
################################################################################

dir.create("revision_out", showWarnings = FALSE)
data.table::fwrite(merge(important_old, hub_rank, by = "TF", all.x = TRUE),
       "revision_out/R2-9_top_regulator_ranks.tsv", sep = "\t")
data.table::fwrite(edges, "revision_out/R2-9_Figure7F_interaction_recovery.tsv", sep = "\t")

