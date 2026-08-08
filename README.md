# Gene Boxplot Explorer

**App Contact:** Yueh-Ting Wang 

**App Name:** Gene Boxplot Explorer

**App Version:** 1.0

**Last Updated:** 2026/08/07

An interactive Shiny app for exploring RNA-seq differential expression results.
Upload a saved DESeq2 `dds` object, search for any gene, and instantly get a
boxplot comparing its expression across the experimental groups — with
adjustable group order and built-in statistical testing.

## Features

- Upload a `.RData` file containing a `DESeqDataSet` (`dds`)
- Search genes by Symbol or ID (auto-completion)
- Choose the grouping column to use as the X axis
- Drag and drop to reorder groups on the X axis
- Toggle log2 scale and switch between t-test / Wilcoxon test
- Download the plot as PDF or PNG

## Requirements

```r
install.packages(c("shiny", "ggplot2", "ggpubr", "sortable", "DT"))
if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
BiocManager::install("DESeq2")
```

## Running the app

```r
shiny::runApp("app.R")
```

## Preparing your data

The app expects a `.RData` file with:

- **Required:** a `DESeqDataSet` named `dds`, already processed with `DESeq()`
  (or at least `estimateSizeFactors()`).
- **Optional:** a gene annotation `data.frame` with `Gene_ID`, `Ensembl_ID`,
  and `Symbol` columns, so genes can be searched by Symbol.

Example:

```r
dds <- DESeq(dds, quiet = TRUE)
save(dds, Gene_matched, file = "Proc_DESeq_data.RData")
```

## License

MIT