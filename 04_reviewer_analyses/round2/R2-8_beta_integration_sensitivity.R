################################################################################
# Reviewer 2, Comment 8
# File: R2-8_beta_integration_sensitivity.R
#
# Sensitivity of the beta-cell integration to treating HPAP donors as separate
# batches, using the SAME SCTransform/anchor workflow as beta_T2D_consolidated_script.R
# (studies > 100 cells; SCT regressing nCount/nFeature/percent.mt; dims 1:30).
# Only changes: HPAP split by donor, batches < 50 cells excluded, and smaller
# k.score / k.weight so that anchor finding and integration work for small batches.
#
#   1. Study and donor mixing (iLISI) among ND beta cells: before integration,
#      current integration, donor-aware integration
#   2. Agreement with current beta clusters (30-NN majority vote, PCs 1:20)
#
# Inputs:
#   - Beta_T2D_raw.rds, beta.integrated.rds
#   - R2-4_donor_ids.R (+ revision_out/GSE81608.csv, GSE153855.csv, Donor_Summary_217.xlsx)
################################################################################

suppressPackageStartupMessages({
  library(Seurat)
  library(lisi)
  library(RANN)
  library(dplyr)
  library(tibble)
})

set.seed(123)

source("R2-4_donor_ids.R")   # make_metadata(): harmonized donor IDs

MIN_BATCH <- 50

################################################################################
### 1. Donor-aware SCT integration (original settings, HPAP split by donor)
################################################################################

# Beta_T2D_raw.rds: unintegrated beta-cell object (not deposited on Zenodo; regenerate with the Figure2_S3 scripts)
data <-
  readRDS("data/Beta_T2D_raw.rds") 
if (!"Study" %in% colnames(data@meta.data))
  data$Study <- data$study

# original study-level eligibility (> 100 cells)
study_counts <- table(data$Study)
data <-
  subset(data, cells = colnames(data)[data$Study %in% names(study_counts)[study_counts > 100]])

data$donor_id <- make_metadata(data)$donor_id
data$integration_batch <-
  ifelse(data$Study == "HPAP", data$donor_id, data$Study)

batch_counts <- table(data$integration_batch)
cat(
  "Batches:",
  length(batch_counts),
  "| excluded (<",
  MIN_BATCH,
  "cells):",
  sum(batch_counts < MIN_BATCH),
  "batches,",
  sum(batch_counts[batch_counts < MIN_BATCH]),
  "cells\n"
)
print(sort(batch_counts[batch_counts < MIN_BATCH]))

data <-
  subset(data, cells = colnames(data)[data$integration_batch %in% names(batch_counts)[batch_counts >= MIN_BATCH]])

data.list <- SplitObject(data, split.by = "integration_batch")
rm(data)
gc()

data.list <- lapply(
  data.list,
  SCTransform,
  vars.to.regress = c("nCount_RNA", "nFeature_RNA", "percent.mt"),
  return.only.var.genes = FALSE,
  verbose = FALSE
)

features  <- SelectIntegrationFeatures(data.list)
data.list <-
  PrepSCTIntegration(object.list = data.list, anchor.features = features)

anchors <-
  FindIntegrationAnchors(
    object.list = data.list,
    normalization.method = "SCT",
    anchor.features = features,
    dims = 1:30,
    k.filter = NA,
    k.score = 30
  )
rm(data.list)
gc()

beta_da <-
  IntegrateData(
    anchorset = anchors,
    dims = 1:30,
    normalization.method = "SCT",
    k.weight = MIN_BATCH - 1
  )
beta_da <- RunPCA(beta_da, verbose = FALSE)

saveRDS(beta_da, "R2-8_beta_donoraware_integrated.rds")

################################################################################
### 2. ND mixing (iLISI) before / current / donor-aware
################################################################################

beta_cur <-
  readRDS("data/beta.integrated.rds")
beta_raw <-
  readRDS("data/Beta_T2D_raw.rds")
cells    <- intersect(colnames(beta_da), colnames(beta_cur))

raw <- beta_raw[, cells]
raw <-
  RunPCA(
    ScaleData(
      FindVariableFeatures(NormalizeData(raw, verbose = FALSE), verbose = FALSE),
      verbose = FALSE
    ),
    npcs = 30,
    verbose = FALSE
  )

emb <- list(
  Before_integration = Embeddings(raw, "pca")[cells, 1:20],
  Current            = Embeddings(beta_cur, "pca")[cells, 1:20],
  Donor_aware        = Embeddings(beta_da, "pca")[cells, 1:20]
)

donor <- beta_da$donor_id[cells]
study <- beta_da$Study[cells]
nd    <- cells[beta_da$Condition[cells] == "ND"]

mixing_8 <- purrr::map_dfr(names(emb), function(e) {
  l <-
    lisi::compute_lisi(emb[[e]][nd,],
                       data.frame(Study = study[nd], Donor = donor[nd]),
                       c("Study", "Donor"))
  tibble::tibble(
    Embedding = e,
    n_ND_cells = length(nd),
    median_iLISI_study = median(l$Study),
    median_iLISI_donor = median(l$Donor)
  )
})
print(mixing_8)

################################################################################
### 3. Agreement with current clusters (30-NN majority vote)
################################################################################

cl <- as.character(beta_cur$monocle_clusters[cells])

nn_agree <- function(e) {
  nn <- RANN::nn2(e, k = 31)$nn.idx[,-1]
  apply(nn, 1, function(i)
    names(which.max(table(cl[i])))) == cl
}

agree_da  <- nn_agree(emb$Donor_aware)
agree_cur <- nn_agree(emb$Current)

cat(
  "Agreement, donor-aware:",
  round(100 * mean(agree_da), 1),
  "% | current (reference):",
  round(100 * mean(agree_cur), 1),
  "%\n"
)

agreement_8 <-
  tibble::tibble(cluster = cl,
                 donor_aware = agree_da,
                 current = agree_cur) %>%
  dplyr::group_by(cluster) %>%
  dplyr::summarise(
    n_cells = dplyr::n(),
    pct_donor_aware = 100 * mean(donor_aware),
    pct_current = 100 * mean(current),
    .groups = "drop"
  )
print(agreement_8)

########################################################
### Check whether trajectory position, or the cluster label, is preserved
# nn <- RANN::nn2(emb$Donor_aware, k = 31)$nn.idx[, -1]
# pt <- beta_cur@meta.data[cells, c("Lineage_1", "Lineage_2", "Lineage_3")]
# sapply(pt, function(p) {
#   nb <- apply(nn, 1, function(i) mean(p[i], na.rm = TRUE))
#   round(cor(p, nb, method = "spearman", use = "complete.obs"), 2)
# })


########################################################
dir.create("revision_out", showWarnings = FALSE)
readr::write_tsv(mixing_8,    "revision_out/R2-8_ND_beta_mixing_iLISI.tsv")
readr::write_tsv(agreement_8,
                 "revision_out/R2-8_donoraware_cluster_agreement.tsv")

