# GEO RNA-seq / Microarray Analysis Workflow

A parameterized, reproducible pipeline for differential expression + GSEA + TF activity
analysis of GEO datasets. **One template, one config per study** — no more copy-pasted
500-line notebooks.

## Why this exists

Previously each dataset had its own ~500-line `.Rmd` with ~80% of the code duplicated.
Now there is:

- **One combined Rmd template** (`1.analysis_template_combined.Rmd`) that handles both
  RNA-seq (DESeq2) and microarray (limma) — the engine is chosen automatically from
  `platform:` in each config.
- **One small YAML config per dataset** in `configs/`
- **Helper functions** in `R/` that do the actual work
- **GSE18597-only time-course extras built into the template**: Session 8 (maSigPro)
  and Session 9 (CollecTRI + ULM TF activity + TF→target network). They only run when
  `gse_id == "GSE18597"`.

DEG-calling threshold across all datasets: **|log2FC| > 0.263 and padj < 0.05**
(set via `lfc_cutoff` / `padj_cutoff` in each config; a `*_DE_significant.csv` is
written per dataset).

To analyze a new dataset, you write a ~20-line YAML — not a 500-line notebook.

## Project structure

```
geo-rnaseq-analysis/
├── R/                              # reusable helper functions
│   ├── packages.R                  # all library() calls in one place
│   ├── utils.R                     # organism mapping, ID conversion, etc.
│   ├── sample_parsers.R            # dispatcher for dataset-specific sample sheets
│   ├── qc_plots.R                  # sample dist, cor, hclust, PCA, UMAP, top-500 MAD
│   ├── de_deseq2.R                 # DESeq2 wrapper (with optional ComBat)
│   ├── de_limma.R                  # limma wrapper (microarray)
│   ├── volcano.R                   # volcano + UP/DOWN labelling
│   └── gsea.R                      # KEGG + GO + custom (Matrisome) GSEA
├── sample_parsers/                 # dataset-specific sample-sheet parsers
│   ├── GSE18597.R
│   ├── GSE112629.R
│   ├── GSE135539.R
│   └── GSE289729.R
├── configs/                        # one YAML per dataset
│   ├── GSE18597.yml                # microarray
│   ├── GSE112629.yml
│   ├── GSE135539.yml               # has batch correction
│   └── GSE289729.yml
├── reference/                      # gene-set / TF reference files
│   ├── Mm_Matrisome_Masterlist.csv
│   ├── Hs_Matrisome_Masterlist_Naba_et_al_2012.csv
├── 1.analysis_template_combined.Rmd   # the ONE notebook: per-dataset analysis + integrated section 10
├── render_all.R                    # 4 per-dataset renders, then the integrated render
├── results/                        # output (gitignored, one folder per dataset)
└── data/                           # raw GEO downloads (gitignored)
```

## Quick start

```r
# Run ALL four datasets (RNA-seq -> DESeq2, GSE18597 -> limma + time-course/TF),
# then the integrated ECM family dotplots. Don't hit "Knit" — run the loop:
source("render_all.R")

# Or render a single dataset (output goes to results/<gse>/):
rmarkdown::render(
  "1.analysis_template_combined.Rmd",
  params      = list(config = "configs/GSE112629.yml"),
  output_file = "results/GSE112629/GSE112629_report.html"
)
```

`render_all.R` renders one report per dataset (skipping any whose report HTML
already exists — set `RENDER_FORCE=1` to force re-render), then renders the
integrated ECM family dotplots once all four DE tables exist. The combined
template auto-selects the engine from each config: DESeq2 for the RNA-seq sets,
limma + maSigPro + CollecTRI-ULM TF activity for GSE18597. Every stage is checkpointed, so
re-runs skip finished work.

## Output layout (per dataset)

Each dataset produces a self-contained folder under `results/`:

```
results/GSE112629/
├── GSE112629_beforeDE.Rdata                  # exprSet, sample_anno, etc.
├── GSE112629_DE_results.Rdata                # dds, res, rld/vsd, DEG table
├── GSE112629_DE_results.csv                  # human-readable DE table
├── GSE112629_GSEA_results.Rdata              # KEGG + GO objects
├── GSE112629_GSEA_KEGG.csv
├── GSE112629_GSEA_GO.csv
├── GSE112629_matrisome_GSEA.csv
├── plots/                                    # all figures (.tiff)
│   ├── boxplot.tiff
│   ├── sample_distance_heatmap.tiff
│   ├── correlation_heatmap.tiff
│   ├── PCA.tiff, UMAP.tiff
│   ├── volcano.tiff
│   ├── gsea_matrix_combined.tiff
│   ├── matrisome_gsea.tiff
│   └── ridgeplot.tiff
└── GSE112629_report.html                     # the knitted report
```

This matches your original `save()` pattern — one `.Rdata` per stage — just organized
into a per-dataset folder.

## Adding a new dataset

1. Write a sample-sheet parser in `sample_parsers/GSEXXXXXX.R`. It must return a list
   with `exprSet` (counts matrix, genes × samples) and `sample_anno` (data.frame with
   rownames = sample IDs and at minimum a `Group` column).
2. Copy an existing config in `configs/` and edit it.
3. Render: `rmarkdown::render("1.analysis_template_combined.Rmd", params = list(config = "configs/GSEXXXXXX.yml"))`

## Key design decisions

- **Sample parsing is the only truly bespoke step** — GEO metadata is wild. The parsers
  do the messy work of building `sample_anno` and `exprSet`. Everything else (QC, DE,
  GSEA, plotting) is shared.
- **Gene-ID flexibility**: the GSEA helper accepts symbol/Ensembl/Entrez and auto-converts.
- **Per-dataset output folders** keep things tidy when running many studies in parallel.
- **GSE18597-specific extras** (maSigPro time-course, CollecTRI-ULM TF activity) live in
  Sessions 8–9 of the combined template, guarded by `gse_id == "GSE18597"` — only
  GSE18597 has the time-course design, so they no-op for the other datasets.
- **Everything is checkpointed**: parsing, DE, GSEA, maSigPro and TF activity each
  write a `.Rdata`. Since 2026-10-01 the DE, GSEA, maSigPro and maSigPro-ORA checkpoints
  store the inputs + settings they were built from and are reused only if those match
  (a changed filter or a new human signature recomputes automatically; before, the file's
  existence was enough). `render_all.R` still skips a whole dataset when its report HTML
  exists -- run with `RENDER_FORCE=1` after any upstream change.
- **Low-count filter (DESeq2)**: >= 10 counts in >= 10% of the samples in the model
  (minimum 3), `min_frac` in each config (2026-10-01; was a fixed smallest-group-size
  `min_samples` of 4 / 3 / 6). The human arm uses >= 10 counts in >= 25%.
- **Cross-dataset ECM family section** (template section 10, formerly
  `2.integrated_ECM_family_dotplots.Rmd`, merged 2026-09-30) runs when the template is
  rendered with `params = list(integrated = TRUE)`. Each per-dataset render ends by saving
  `results/<GSE>/<GSE>_results_bundle.rds` (DE, GO/KEGG GSEA, matrisome GSEA, thresholds);
  section 10 reads only these four bundles and writes `results_integrated/` (plots, CSVs,
  `integrated_results_bundle.rds`). `render_all.R` does both steps; a dataset is re-rendered
  if its HTML or its bundle is missing.
- **Human inputs** (`input/`): `human_signature_GSE153960.csv` (stage-1
  `matrisome_concordant_signature.csv`) and `human_DE_<cohort>_<region>.csv`; recopy after
  re-running human stage 1.

## Review log -- 2026-09-28

Bugs found and fixed (details in `../1.new_human_analysis/VERIFICATION.md`, "Mouse arm"):

- **Cross-species gene matching** (integrated section 10.4 / 10.5) used
  `toupper(mouse_symbol)`, which missed 61 Naba genes with renamed orthologs and paired 16 with
  the WRONG gene (e.g. mouse Cxcl2 vs human CXCL2; the true ortholog of human CXCL2 is mouse
  Cxcl1). Now `mouse_to_human()` in `R/utils.R` (babelgene ortholog table). Mouse category NES
  moved by <= 0.105; no significance call changed.
- **Human DEG rings** in the human+mouse family plots used the mouse threshold (0.263); human
  cells now use the human project threshold (|log2FC| > 0.5).
- **Core vs associated overlay colours** (`R/gsea.R`) were assigned by result row order (sorted
  by p), so Core was red in one dataset and blue in another. Now by set name.
- **GSE18597 probe collapse** grouped expression rows by an annotation vector in GPL file order
  instead of the matrix's row order. Harmless today (only 3 symbol-less AFFX probes differ;
  output verified identical) but fixed.
- **GSE135539 count columns** were labelled by position; now matched on the sample number in
  the GEO title (verified identical today).
- `scripts/export_ecm_deg_files.R` looked for `DEG_DEseq2` / `nrDEG`, which the current template
  no longer saves (`DEG`), so it silently skipped every dataset.

Flagged, not changed (methodological choices for you to decide):

- GSEA ranks genes by **apeglm-shrunken log2FC** (after `na.omit` drops padj-NA genes); the
  human arm ranks by the Wald statistic. The human-vs-mouse NES comparison is therefore not
  like-for-like.
- gseGO / gseKEGG / matrisome GSEA run **unseeded**, so their p-values change run to run.
- maSigPro k is chosen by k-means silhouette but clusters are cut by hclust (see.genes).
- maSigPro's signature path still points at `../1.1-human-NYGC-153960/results/`.
