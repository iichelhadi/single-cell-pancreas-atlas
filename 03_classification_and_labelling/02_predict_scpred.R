#!/usr/bin/env Rscript
# Apply the trained scPred model to the integrated atlas.


suppressPackageStartupMessages({
  library(Seurat)
  library(scPred)
})

# ---- CONFIG -----------------------------------------------------------------
in_rds    <- "output/seurat.integrated_harmony_20_20_clean.rds"
model_rds <- "output/scPred_mda.rds"
out_dir   <- "output"
# -----------------------------------------------------------------------------

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
x <- readRDS(in_rds)
model <- readRDS(model_rds)

Idents(x) <- "RNA_snn_res.0.2"

x <- scPredict(x, model, max.iter.harmony = 50, threshold = 0.9)

saveRDS(x,
        file.path(
          out_dir,
          "scRNA_integrated_harmony_classified_20_20.rds"
        ))
