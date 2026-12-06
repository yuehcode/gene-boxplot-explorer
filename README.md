# Gene Boxplot Explorer

**App Contact:** Yueh-Ting Wang 

**App Name:** Gene Boxplot Explorer

**App Version:** 1.2

**Last Updated:** 2026/12/06

An interactive Shiny app for exploring RNA-seq differential expression results.
Upload a saved DESeq2 `dds` object, search for any gene, and instantly get a
boxplot comparing its expression across the experimental groups — with
adjustable group order and built-in statistical testing.

## Features

- Upload a `.RData` file containing a `DESeqDataSet` (`dds`)
- Search genes by Symbol or ID (auto-completion)
- Compare several genes at once (up to 30): pick them one by one or paste a
  gene list (Symbols or IDs, one per line or separated by commas/spaces).
  Each gene gets its own panel, with adjustable panels per row and an option
  for a separate Y axis per gene
- Choose the grouping column to use as the X axis
- Drag and drop to reorder groups on the X axis
- Toggle log2 scale and choose the statistic shown on the plot:
  - **DESeq2 padj** (default): Wald test from `results(dds, contrast = ...)`,
    Benjamini-Hochberg adjusted across all genes, for every pair of groups
  - t-test / Wilcoxon on the gene's normalized counts (not multiple-testing adjusted)
- Table of DESeq2 `log2FoldChange`, `pvalue` and `padj` for every gene and pair of groups
- Download the plot as PDF or PNG

## Installation

Tested with **R 4.4.3** and **Bioconductor 3.20**. The exact package versions
used during development are recorded in `renv.lock` (managed by
[renv](https://rstudio.github.io/renv/)).

### Recommended: restore the exact package versions with renv

1. Get the code: on GitHub click **Code → Download ZIP** (then unzip it), or run

   ```bash
   git clone https://github.com/yuehcode/gene-boxplot-explorer.git
   ```

2. Open `gene-boxplot-explorer.Rproj` in RStudio (or start R inside this folder).
   The project's `.Rprofile` activates renv automatically and installs renv
   itself if it is missing.

3. In the R console, install every package at the version listed in `renv.lock`
   (only needed once; it can take a while the first time, mostly for DESeq2):

   ```r
   renv::restore()
   ```

`renv.lock` downloads CRAN packages from a dated
[Posit Package Manager](https://packagemanager.posit.co/) snapshot
(`https://packagemanager.posit.co/cran/2026-08-05`), so macOS and Windows users
get ready-made binaries of these exact versions instead of having to compile
them. The packages go into this project's own library, so they will not change
the packages used by your other R projects. Using R 4.4.x is recommended: with a
different R version, renv will warn you and some packages may need to be
compiled or may fail to install.

**Troubleshooting:** if `renv::restore()` stops with a compile error such as
`'openssl/opensslv.h' file not found`, a package is being built from source and
needs a system library (on macOS: `brew install openssl`; on Ubuntu:
`sudo apt install libssl-dev`). Install it and run `renv::restore()` again.

### Alternative: install the latest versions yourself

This skips `renv.lock` and installs whatever versions are current today, which
may differ from the versions the app was tested with.

```r
install.packages(c("shiny", "ggplot2", "ggpubr", "sortable", "DT"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("DESeq2")
```

If you go this way inside the project folder, renv is still active; run
`renv::deactivate()` first if you want to use your normal R library instead.

## Running the app

```r
shiny::runApp("app.R")
```

## Preparing your data

The app expects a `.RData` file with:

- **Required:** a `DESeqDataSet` named `dds`, already processed with `DESeq()`
  (or at least `estimateSizeFactors()`).
  DESeq2 padj needs `DESeq()` to have been run (Wald test, the default) and
  the grouping column to be in `design(dds)`, e.g. `~ condition` or
  `~ batch + condition`. Otherwise the app falls back to showing a note and
  you can still use the t-test / Wilcoxon options.
- **Optional:** a gene annotation `data.frame` with `Gene_ID`, `Ensembl_ID`,
  and `Symbol` columns, so genes can be searched by Symbol.

Example:

```r
dds <- DESeq(dds, quiet = TRUE)
save(dds, Gene_matched, file = "Proc_DESeq_data.RData")
```

## License

MIT