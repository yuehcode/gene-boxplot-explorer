##############################################################################
# Gene Boxplot Explorer (Shiny app)
#
# Features:
#   1. Upload a saved .RData file (must contain a DESeqDataSet object, `dds`,
#      that has already been processed with DESeq()/estimateSizeFactors().
#      If the same .RData also contains a gene annotation table (must have
#      Gene_ID / Ensembl_ID / Symbol columns), it will be auto-detected and
#      used to enable searching genes by Symbol.)
#   2. Search / select a gene (by Symbol or by ID)
#   3. Choose which colData(dds) column to use for grouping (e.g. "condition")
#   4. Drag-and-drop to reorder the groups shown on the X axis
#   5. Toggle log2 scale / statistical test method:
#        - DESeq2 padj (default): Wald test from results(dds, contrast = ...),
#          Benjamini-Hochberg adjusted across ALL genes. Requires the grouping
#          column to be part of design(dds) and dds to have been run with DESeq().
#        - t-test or Wilcoxon on this gene's normalized counts (unadjusted)
#      A table of DESeq2 log2FoldChange / pvalue / padj is shown for every pair.
#   6. Set a custom output size (width/height in inches, and PNG dpi) and
#      download the plot as PDF or PNG at that size
#
# How to run:
#   1. Install required packages (only once):
#        install.packages(c("shiny", "ggplot2", "ggpubr", "sortable", "DT"))
#        if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
#        BiocManager::install("DESeq2")
#   2. Open this folder in R / RStudio and run:
#        shiny::runApp("app.R")
##############################################################################

suppressPackageStartupMessages({
  library(shiny)
  library(DESeq2)
  library(ggplot2)
  library(ggpubr)
  library(sortable)   # provides the drag-and-drop ranking UI (bucket_list / rank_list)
  library(DT)
})

options(shiny.maxRequestSize = 300 * 1024^2)  # allow uploads up to 300MB

##############################################################################
## DESeq2 helpers (padj from results())
##############################################################################

# Can we take Wald-test results from this dds for this grouping column?
# Returns NULL if yes, otherwise a short human-readable reason.
deseq_unavailable_reason <- function(dds, group_col) {
  if (is.null(dispersions(dds)) || length(resultsNames(dds)) == 0) {
    return("this dds has not been run through DESeq().")
  }
  if (identical(attr(dds, "test"), "LRT")) {
    return("this dds was run with DESeq(test = \"LRT\"); pairwise Wald padj is not available.")
  }
  if (!group_col %in% all.vars(design(dds))) {
    return(paste0("'", group_col, "' is not in the dds design (",
                  paste(deparse(design(dds)), collapse = ""), "). ",
                  "Pick a grouping column that is in the design."))
  }
  NULL
}

# Wald-test results for one pair of groups (numerator vs denominator).
# DESeq2 computes padj across ALL genes (BH + independent filtering), so the
# full results table is computed once per pair, stored in `cache` (an
# environment), and reused for every gene the user looks at afterwards.
pair_results <- function(dds, group_col, numerator, denominator, cache) {
  lv <- sort(c(numerator, denominator))
  key <- paste(group_col, lv[2], lv[1], sep = "||")
  if (is.null(cache[[key]])) {
    cache[[key]] <- as.data.frame(results(dds, contrast = c(group_col, lv[2], lv[1])))
  }
  res <- cache[[key]]
  # Stored as lv[2] vs lv[1]; flip the sign if the requested direction is reversed
  # (p-values / padj are identical in both directions).
  if (numerator != lv[2]) {
    res$log2FoldChange <- -res$log2FoldChange
    res$stat <- -res$stat
  }
  res
}

# "padj = 0.012", "padj = 3.40e-05", "padj = NA"
format_padj <- function(p) {
  out <- ifelse(p < 0.001,
                formatC(p, format = "e", digits = 2),
                formatC(p, format = "f", digits = 3))
  out[is.na(p)] <- "NA"
  paste("padj =", out)
}

##############################################################################
## UI
##############################################################################

ui <- fluidPage(
  titlePanel("Gene Boxplot Explorer"),
  
  sidebarLayout(
    sidebarPanel(
      width = 4,
      
      fileInput("rdata_file", "1. Upload .RData (must contain a dds object already processed with DESeq())",
                accept = ".RData"),
      
      helpText("If the uploaded .RData also contains a gene annotation table",
               "(with Ensembl_ID / Symbol columns), it will be auto-detected",
               "and used to enable gene search by Symbol; otherwise you can",
               "only search using rownames(dds)."),
      
      uiOutput("group_col_ui"),
      
      uiOutput("gene_select_ui"),
      
      hr(),
      strong("2. Drag to reorder the X-axis groups"),
      helpText("Left to right here matches left to right in the plot. Drag the boxes to reorder."),
      uiOutput("order_ui"),
      
      hr(),
      checkboxInput("log_scale", "Use log2(normalized count + 1) on the Y axis", value = TRUE),
      radioButtons("test_method", "Statistical test",
                   choices = c("DESeq2 padj" = "deseq2", "t-test" = "t.test", "Wilcoxon" = "wilcox.test"),
                   selected = "deseq2", inline = TRUE),
      helpText("DESeq2 padj: Wald test from results(dds), Benjamini-Hochberg adjusted",
               "across all genes (the grouping column must be in design(dds)).",
               "t-test / Wilcoxon: run on this gene's normalized counts only, not adjusted",
               "for multiple testing."),
      
      hr(),
      strong("3. Download settings"),
      helpText("Output size applies to both the PDF and PNG download."),
      fluidRow(
        column(6, numericInput("out_width", "Width (in)", value = 6, min = 2, max = 20, step = 0.5)),
        column(6, numericInput("out_height", "Height (in)", value = 6, min = 2, max = 20, step = 0.5))
      ),
      numericInput("out_dpi", "PNG resolution (dpi)", value = 300, min = 72, max = 600, step = 50),
      downloadButton("download_pdf", "Download PDF"),
      downloadButton("download_png", "Download PNG")
    ),
    
    mainPanel(
      width = 8,
      plotOutput("boxplot", height = "550px"),
      br(),
      h4("DESeq2 results for this gene"),
      uiOutput("deseq_note"),
      DTOutput("deseq_table_out"),
      br(),
      h4("Normalized counts for this gene, by sample"),
      DTOutput("sample_table")
    )
  ),
  
  hr(),
  fluidRow(
    column(12,
           div(
             style = "color: #888; font-size: 0.85em; padding-bottom: 15px;",
             strong("App Contact:"), " Yueh-Ting Wang", br(),
             strong("App Name:"), " Gene Boxplot Explorer", br(),
             strong("App Version:"), " 1.1", br(),
             strong("Last Updated:"), " 2026/12/05"
           )
    )
  )
)

##############################################################################
## SERVER
##############################################################################

server <- function(input, output, session) {
  
  ## ---- 1. Load the uploaded .RData ----------------------------------------
  loaded <- reactiveValues(dds = NULL, gene_ref = NULL)
  deseq_cache <- new.env()   # DESeq2 results tables, one per (grouping column, pair)
  
  observeEvent(input$rdata_file, {
    req(input$rdata_file)
    e <- new.env()
    load(input$rdata_file$datapath, envir = e)
    obj_names <- ls(e)
    
    # Find the dds object (DESeqDataSet class)
    dds_name <- obj_names[sapply(obj_names, function(n) is(get(n, envir = e), "DESeqDataSet"))]
    validate(need(length(dds_name) > 0,
                  "Could not find a DESeqDataSet object (dds) in this .RData file. Please check the file contents."))
    dds <- get(dds_name[1], envir = e)
    
    # If dds hasn't been processed with DESeq() yet, make sure normalized
    # counts are at least available by running estimateSizeFactors()
    if (!"baseMean" %in% names(mcols(dds))) {
      if (is.null(sizeFactors(dds))) dds <- estimateSizeFactors(dds)
    }
    rm(list = ls(deseq_cache), envir = deseq_cache)   # new file -> drop old results
    loaded$dds <- dds
    
    # Find a gene annotation table (data.frame with Ensembl_ID / Symbol columns)
    ref_name <- obj_names[sapply(obj_names, function(n) {
      obj <- get(n, envir = e)
      is.data.frame(obj) && all(c("Ensembl_ID", "Symbol") %in% colnames(obj))
    })]
    if (length(ref_name) > 0) {
      loaded$gene_ref <- get(ref_name[1], envir = e)
    } else {
      loaded$gene_ref <- NULL
    }
  })
  
  ## ---- 2. Dynamic UI: choose the grouping column ---------------------------
  # Only categorical columns (factor / character) are offered as choices.
  # DESeq2 automatically adds numeric columns such as "sizeFactor" to
  # colData(dds) (created by estimateSizeFactors()/DESeq() to correct for
  # library size). That is a continuous value, almost unique per sample, and
  # is NOT a grouping variable, so it is filtered out here.
  output$group_col_ui <- renderUI({
    req(loaded$dds)
    cd <- colData(loaded$dds)
    is_categorical <- sapply(as.data.frame(cd), function(x) is.factor(x) || is.character(x))
    choices <- colnames(cd)[is_categorical]
    validate(need(length(choices) > 0,
                  "No categorical column found in colData(dds) to use for grouping."))
    selectInput("group_col", "Choose grouping column (X axis)", choices = choices,
                selected = if ("condition" %in% choices) "condition" else choices[1])
  })
  
  ## ---- 3. Dynamic UI: search / select a gene --------------------------------
  #
  # Design note: the option "value" is always the exact rowname of dds.
  # This way, regardless of what format the dds rownames use (plain Ensembl
  # ID, or a combined "ID_Symbol" format), whatever the user picks can be
  # used directly to index into rownames(dds) with no ambiguity.
  #
  # The option "label" (what's displayed and searched) shows the Symbol
  # whenever available; if a gene has no official Symbol (Gene_ref$Symbol is
  # blank), the raw ID is shown instead, so unnamed genes remain searchable.
  gene_choices <- reactive({
    req(loaded$dds)
    ids <- rownames(loaded$dds)
    
    if (!is.null(loaded$gene_ref) && "Gene_ID" %in% colnames(loaded$gene_ref)) {
      ref <- loaded$gene_ref
      m <- match(ids, ref$Gene_ID)
      symbol <- ref$Symbol[m]
      ensembl <- ref$Ensembl_ID[m]
      label <- ifelse(is.na(symbol) | symbol == "",
                      ids,                                   # no symbol -> show the ID
                      paste0(symbol, "  (", ensembl, ")"))    # has symbol -> "Symbol (Ensembl_ID)"
    } else {
      label <- ids   # no annotation table available, just show the rowname
    }
    
    setNames(ids, label)   # names() = dropdown label, values = the exact ID used to match rownames(dds)
  })
  
  output$gene_select_ui <- renderUI({
    req(loaded$dds)
    selectizeInput("gene", "3. Search / select a gene (by Symbol or ID)", choices = NULL,
                   options = list(placeholder = "Type a gene name or ID...", maxOptions = 15))
  })
  
  observeEvent(loaded$dds, {
    req(loaded$dds)
    updateSelectizeInput(session, "gene", choices = gene_choices(), server = TRUE)
  })
  
  ## ---- 4. Dynamic UI: drag-and-drop group ordering -------------------------
  output$order_ui <- renderUI({
    req(loaded$dds, input$group_col)
    grp_levels <- sort(unique(as.character(colData(loaded$dds)[[input$group_col]])))
    rank_list(
      text = NULL,
      labels = grp_levels,
      input_id = "group_order"
    )
  })
  
  ## ---- 5. Resolve the selected gene's ID ------------------------------------
  # input$gene is already an exact rowname of dds, so no further lookup is needed.
  ens_id <- reactive({
    req(input$gene, loaded$dds)
    validate(need(input$gene %in% rownames(loaded$dds),
                  "Could not find this gene. Please re-select it from the search box."))
    input$gene
  })
  
  # Display name used for the plot title: Symbol if available, otherwise the raw ID
  gene_label <- reactive({
    req(ens_id())
    if (!is.null(loaded$gene_ref) && "Gene_ID" %in% colnames(loaded$gene_ref)) {
      sym <- loaded$gene_ref$Symbol[loaded$gene_ref$Gene_ID == ens_id()]
      if (length(sym) > 0 && !is.na(sym[1]) && sym[1] != "") return(sym[1])
    }
    ens_id()
  })
  
  ## ---- 6. Build the data.frame used for plotting ----------------------------
  plot_df <- reactive({
    req(ens_id(), input$group_col, input$group_order)
    dds <- loaded$dds
    
    norm_counts <- counts(dds, normalized = TRUE)
    validate(need(ens_id() %in% rownames(norm_counts),
                  "This gene is not in dds (it may have been removed by a low-expression filter)."))
    
    df <- data.frame(
      sample = colnames(dds),
      expression = as.numeric(norm_counts[ens_id(), ]),
      group = as.character(colData(dds)[[input$group_col]]),
      stringsAsFactors = FALSE
    )
    
    # Keep only the groups currently present in the rank_list, and set factor
    # levels according to the drag-and-drop order
    df <- df[df$group %in% input$group_order, ]
    df$group <- factor(df$group, levels = input$group_order)
    df
  })
  
  ## ---- 6b. DESeq2 results for the selected gene ------------------------------
  # NULL when DESeq2 results can be used, otherwise the reason they can't.
  deseq_status <- reactive({
    req(loaded$dds, input$group_col)
    deseq_unavailable_reason(loaded$dds, input$group_col)
  })
  
  # One row per pair of groups. group1 = left group, group2 = right group
  # (X-axis order), and log2FoldChange = group2 vs group1.
  deseq_table <- reactive({
    df <- plot_df()
    req(is.null(deseq_status()))
    grps <- levels(df$group)
    req(length(grps) >= 2)
    pairs <- combn(grps, 2, simplify = FALSE)
    
    rows <- tryCatch(
      withProgress(message = "Computing DESeq2 results (first time per pair only)...", value = 0, {
        lapply(pairs, function(pr) {
          res <- pair_results(loaded$dds, input$group_col,
                              numerator = pr[2], denominator = pr[1], cache = deseq_cache)
          incProgress(1 / length(pairs))
          r <- res[ens_id(), ]
          data.frame(group1 = pr[1], group2 = pr[2],
                     comparison = paste(pr[2], "vs", pr[1]),
                     baseMean = r$baseMean, log2FoldChange = r$log2FoldChange,
                     lfcSE = r$lfcSE, pvalue = r$pvalue, padj = r$padj,
                     stringsAsFactors = FALSE)
        })
      }),
      error = function(e) e
    )
    validate(need(!inherits(rows, "error"),
                  paste("DESeq2 results() failed:", if (inherits(rows, "error")) conditionMessage(rows))))
    do.call(rbind, rows)
  })
  
  ## ---- 7. Build the plot (shared by on-screen display and downloads) -------
  make_plot <- function() {
    df <- plot_df()
    symbol_label <- gene_label()
    
    if (input$log_scale) {
      df$plot_value <- log2(df$expression + 1)
      y_lab <- "log2(Normalized count + 1)"
    } else {
      df$plot_value <- df$expression
      y_lab <- "Normalized count"
    }
    
    p <- ggplot(df, aes(x = group, y = plot_value, fill = group)) +
      geom_boxplot(outlier.shape = NA, alpha = 0.6, width = 0.6) +
      geom_jitter(width = 0.15, size = 2.5, shape = 21, color = "black") +
      labs(title = symbol_label, x = NULL, y = y_lab) +
      theme_bw(base_size = 15) +
      theme(legend.position = "none", plot.title = element_text(face = "bold"))
    
    if (input$test_method == "deseq2") {
      reason <- deseq_status()
      if (!is.null(reason)) {
        p <- p + labs(subtitle = "DESeq2 padj not available (see the note below the plot)")
      } else if (nlevels(df$group) >= 2) {
        tab <- deseq_table()
        y_top  <- max(df$plot_value, na.rm = TRUE)
        y_span <- diff(range(df$plot_value, na.rm = TRUE))
        if (y_span == 0) y_span <- 1
        # Stack brackets so that short (neighbouring) comparisons sit lowest
        span <- match(tab$group2, levels(df$group)) - match(tab$group1, levels(df$group))
        tab$y.position <- y_top + y_span * 0.12 * rank(span, ties.method = "first")
        tab$label <- format_padj(tab$padj)
        p <- p +
          stat_pvalue_manual(tab, label = "label", y.position = "y.position",
                             tip.length = 0.01, size = 4.5) +
          labs(caption = "DESeq2 Wald test, BH-adjusted across all genes")
      }
    } else if (nlevels(df$group) == 2) {
      p <- p + stat_compare_means(method = input$test_method, label = "p.format")
    } else if (nlevels(df$group) > 2) {
      comparisons <- combn(levels(df$group), 2, simplify = FALSE)
      p <- p + stat_compare_means(comparisons = comparisons,
                                  method = input$test_method,
                                  label = "p.format")
    }
    p
  }
  
  output$boxplot <- renderPlot({
    req(plot_df())
    make_plot()
  })
  
  output$sample_table <- renderDT({
    req(plot_df())
    datatable(plot_df()[, c("sample", "group", "expression")],
              rownames = FALSE, options = list(pageLength = 8))
  })
  
  output$deseq_note <- renderUI({
    req(loaded$dds, input$group_col)
    reason <- deseq_status()
    if (is.null(reason)) {
      helpText("log2FoldChange = right group vs left group (X-axis order).",
               "padj = BH-adjusted p-value across all genes; NA means DESeq2",
               "filtered this gene out (low counts or a count outlier).")
    } else {
      div(style = "color: #b35900;", paste("DESeq2 results not available:", reason))
    }
  })
  
  output$deseq_table_out <- renderDT({
    req(is.null(deseq_status()))
    num_cols <- c("baseMean", "log2FoldChange", "lfcSE", "pvalue", "padj")
    tab <- deseq_table()[, c("comparison", num_cols)]
    formatSignif(datatable(tab, rownames = FALSE, options = list(dom = "t", pageLength = 50)),
                 columns = num_cols, digits = 3)
  })
  
  ## ---- 8. Download the plot --------------------------------------------------
  # Output size (width/height in inches) is user-adjustable via the sidebar
  # inputs. req() falls back safely if the app somehow renders before those
  # inputs are ready, rather than erroring out.
  output$download_pdf <- downloadHandler(
    filename = function() paste0(gene_label(), "_boxplot.pdf"),
    content = function(file) {
      req(input$out_width, input$out_height)
      ggsave(file, make_plot(), width = input$out_width, height = input$out_height, units = "in")
    }
  )
  output$download_png <- downloadHandler(
    filename = function() paste0(gene_label(), "_boxplot.png"),
    content = function(file) {
      req(input$out_width, input$out_height, input$out_dpi)
      ggsave(file, make_plot(), width = input$out_width, height = input$out_height,
             units = "in", dpi = input$out_dpi)
    }
  )
}

shinyApp(ui, server)