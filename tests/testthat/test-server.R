# Tests that run the Shiny server with simulated inputs (no browser needed)

test_that("one gene: padj table matches DESeq2 results() and the plot title is the Symbol", {
  testServer(app, {
    start_app(session, gene = rownames(test_data$dds)[1])
    tab <- deseq_table()
    expect_equal(nrow(tab), 3)   # 3 groups -> 3 pairs
    ref <- results(test_data$dds, contrast = c("condition", "KO", "WT"))[rownames(test_data$dds)[1], ]
    expect_equal(tab$padj[tab$comparison == "KO vs WT"], ref$padj)
    expect_equal(make_plot()$labels$title, "Gene1")
  })
})

test_that("reordering the groups flips log2FoldChange but not padj", {
  testServer(app, {
    start_app(session, gene = rownames(test_data$dds)[1])
    before <- deseq_table()
    session$setInputs(group_order = c("KO", "WT", "Het"))
    after <- deseq_table()
    expect_equal(after$comparison[1], "WT vs KO")
    expect_equal(after$log2FoldChange[1], -before$log2FoldChange[1])
    expect_equal(after$padj[1], before$padj[1])
  })
})

test_that("several genes: one row per gene and pair, panels in the order picked", {
  testServer(app, {
    ids <- rownames(test_data$dds)[c(1, 4, 5)]
    start_app(session, gene = ids)
    expect_equal(nrow(deseq_table()), 9)   # 3 genes x 3 pairs
    expect_equal(levels(plot_df()$gene),
                 c("Gene1", "Gene4 (ENSMUSG00000000004)", "Gene4 (ENSMUSG00000000005)"))
    expect_equal(file_stem(), "3_genes")
    expect_no_error(ggplot2::ggplot_build(make_plot()))
  })
})

test_that("a grouping column outside the design shows a note instead of padj", {
  testServer(app, {
    start_app(session, gene = rownames(test_data$dds)[1])
    session$setInputs(group_col = "batch", group_order = c("b1", "b2", "b3"))
    expect_match(deseq_status(), "not in the dds design")
    expect_match(make_plot()$labels$subtitle, "not available")
  })
})

test_that("t-test and Wilcoxon plots still build", {
  testServer(app, {
    start_app(session, gene = rownames(test_data$dds)[c(1, 2)])
    for (m in c("t.test", "wilcox.test")) {
      session$setInputs(test_method = m)
      expect_no_error(ggplot2::ggplot_build(make_plot()))
    }
  })
})

test_that("pasting a gene list reports what was matched and what was not", {
  testServer(app, {
    start_app(session, gene = rownames(test_data$dds)[1])
    session$setInputs(gene_paste = "Gene7 Gene8 bogus1", gene_paste_add = 1)
    expect_match(paste_msg(), "Matched 2 gene")
    expect_match(paste_msg(), "Not found: bogus1")
  })
})