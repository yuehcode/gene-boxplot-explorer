# testthat runs this file automatically before the tests.
# It loads the app and builds a small simulated DESeq2 dataset that every test can use.

suppressPackageStartupMessages({
  library(shiny)
  library(DESeq2)
})

# Load app.R (two folders up from tests/testthat) into its own environment, so the
# tests can use the Shiny app object and the helper functions defined in app.R.
app_env <- new.env()
app <- source(testthat::test_path("..", "..", "app.R"), local = app_env)$value

# Simulated data: 2000 genes, 9 samples in 3 groups (WT / KO / Het), run through DESeq().
# `batch` is a second grouping column that is NOT in the design (to test the warning).
make_test_data <- function() {
  set.seed(1)
  dds <- makeExampleDESeqDataSet(n = 2000, m = 9, betaSD = 1)
  dds$condition <- factor(rep(c("WT", "KO", "Het"), each = 3))
  dds$batch <- rep(c("b1", "b2", "b3"), 3)
  design(dds) <- ~ condition
  dds <- DESeq(dds, quiet = TRUE)
  rownames(dds) <- sprintf("ENSMUSG%011d", seq_len(nrow(dds)))
  
  # Gene annotation table: Gene1, Gene2, ... with two special cases
  Gene_matched <- data.frame(Gene_ID = rownames(dds), Ensembl_ID = rownames(dds),
                             Symbol = paste0("Gene", seq_len(nrow(dds))))
  Gene_matched$Symbol[5] <- "Gene4"   # two IDs share the Symbol "Gene4"
  Gene_matched$Symbol[6] <- ""        # one gene without a Symbol
  
  path <- tempfile(fileext = ".RData")
  save(dds, Gene_matched, file = path)
  list(path = path, dds = dds, Gene_matched = Gene_matched)
}
test_data <- make_test_data()

# Upload the test file and set the usual inputs (extra inputs can be passed in `...`)
start_app <- function(session, ...) {
  session$setInputs(rdata_file = list(datapath = test_data$path, name = "test.RData"))
  session$setInputs(group_col = "condition", group_order = c("WT", "KO", "Het"),
                    log_scale = TRUE, test_method = "deseq2", facet_ncol = 3, free_y = TRUE, ...)
}