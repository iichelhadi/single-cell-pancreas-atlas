# scRNA-seq object construction (CODE-1)

`build_atlas.R` is a manifest-driven refactor of `scRNA_consolidation_part1v20.R`, **not a new analytical workflow**. `samples.tsv` was extracted from the source and retains its **116 sample entries in the original merge order**, with their barcode prefixes, per-sample QC expressions, PCA dimensions and expected doublet fractions. The 116 entries are the sample objects in this source script, not the total number of datasets in the atlas.

## Run

Set the paths in the CONFIG block at the top of `build_atlas.R` (`data_root`, `samples_file`, `donor_meta`, `out_dir`), then:

```bash
Rscript build_atlas.R
```

`data_root` is the directory containing `scRNAseq/`; input paths in the manifest are relative to it. Source count matrices are not included.

## Steps

- Read SoupX-corrected 10x count matrices (except two GSE150724 runs, SRR11804776 and SRR11804777, which use the Cell Ranger filtered matrices) or platform-specific count matrices, as specified per row.
- Create Seurat objects, calculate mitochondrial/ribosomal percentages, restrict to protein-coding genes, and apply **sample-specific** QC filters.
- Per sample: normalization, 2,000 variable features, regression, 50-PC PCA, sample-specific neighbor/UMAP dimensions, and DoubletFinder (`doublet_status`) with the source-specific expected doublet fractions.
- Merge the pre-normalization objects in the original order with the original prefixes, and add donor metadata.
- Remove excluded studies, run scDblFinder on the merged object, and define `doublet_final` (Doublet if called by either method).

Doublets are removed before integration in `02_integration/run_harmony.R` (`doublet_final == "Singlet"`).

## Outputs (`out_dir`)

- `merged_seurat_raw.rds`, `merged_seurat_raw2.rds` (with donor metadata), `meta_raw.tsv`
- `tissue_meta.tsv`
- `scRNA_consolidation_part1.rds`: input to classification and integration
- `sessionInfo.txt`

## Validation limits

This refactor has been statically checked against the source, **not executed on the original count matrices**. Identical output is not guaranteed without the original R/Seurat/DoubletFinder/scDblFinder versions, random seeds and donor metadata; UMAP and clustering in particular can change across versions. The source used `min.genes = 200`, mapped here to `min.features = 200`. The `doubletFinder_v3` and `paramSweep_v3` functions may require the historical DoubletFinder version.
