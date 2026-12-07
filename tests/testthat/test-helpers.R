# Tests for the small helper functions at the top of app.R

test_that("match_gene_tokens finds Symbols and IDs, ignoring case", {
  hit <- app_env$match_gene_tokens("gene1, GENE2\nGene4;ENSMUSG00000000006  nope",
                                   rownames(test_data$dds), test_data$Gene_matched)
  # Gene4 matches two IDs (4 and 5); ENSMUSG...06 is matched by its ID
  expect_setequal(hit$ids, rownames(test_data$dds)[c(1, 2, 4, 5, 6)])
  expect_equal(hit$missing, "nope")
})

test_that("format_padj formats small, normal and missing values", {
  expect_equal(app_env$format_padj(c(0.0123, 3.4e-05, NA)),
               c("padj = 0.012", "padj = 3.40e-05", "padj = NA"))
})

test_that("safe_filename replaces characters that are not safe in file names", {
  expect_equal(app_env$safe_filename("Gene4 (ENSMUSG1)"), "Gene4_ENSMUSG1_")
})

test_that("deseq_unavailable_reason says when DESeq2 padj cannot be used", {
  expect_null(app_env$deseq_unavailable_reason(test_data$dds, "condition"))
  expect_match(app_env$deseq_unavailable_reason(test_data$dds, "batch"), "not in the dds design")
  raw <- estimateSizeFactors(makeExampleDESeqDataSet(n = 100, m = 6))
  expect_match(app_env$deseq_unavailable_reason(raw, "condition"), "not been run through DESeq")
})

test_that("pair_results matches results() and flips the sign for the reverse direction", {
  cache <- new.env()
  ref <- as.data.frame(results(test_data$dds, contrast = c("condition", "KO", "WT")))
  ko_vs_wt <- app_env$pair_results(test_data$dds, "condition", "KO", "WT", cache)
  wt_vs_ko <- app_env$pair_results(test_data$dds, "condition", "WT", "KO", cache)
  expect_equal(ko_vs_wt$padj, ref$padj)
  expect_equal(ko_vs_wt$log2FoldChange, ref$log2FoldChange)
  expect_equal(wt_vs_ko$log2FoldChange, -ref$log2FoldChange)
  expect_equal(wt_vs_ko$padj, ref$padj)
  expect_length(ls(cache), 1)   # computed once, reused for the reverse direction
})