# ============================================================
# GBM Network Dashboard — Phase 0 feasibility test
# Runs in the browser via Shinylive (webR). Tests:
#   1. loading the processed .rds from the drive (or synthetic demo data)
#   2. drawing a Kaplan-Meier curve for one gene and one split
#   3. which required packages are available in the browser
#   4. speed of the slow steps (permutations, genome-wide DE)
# ============================================================
library(shiny)
library(ggplot2)
library(survival)

# Shiny auto-loads R/; this is a fallback in case the runtime does not.
if (!exists("make_split", mode = "function")) {
  for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f, local = FALSE)
}

options(shiny.maxRequestSize = 500 * 1024^2)   # allow large .rds files

# ---------------- helpers ----------------
resolve_gene <- function(gene, genes) {
  g <- trimws(gene)
  hit <- genes[toupper(genes) == toupper(g)]
  if (length(hit)) return(list(gene = hit[1], msg = NULL))
  sugg <- utils::head(agrep(g, genes, value = TRUE, max.distance = 1), 5)
  list(gene = NULL,
       msg = paste0("Gene '", g, "' not found.",
                    if (length(sugg)) paste0(" Did you mean: ", paste(sugg, collapse = ", "), "?") else ""))
}

surv_inputs <- function(d, gene) {
  keep <- d$clinical$os_valid %in% TRUE
  list(time = d$clinical$OS[keep], event = d$clinical$event[keep], x = d$expr[gene, keep])
}

# ---------------- UI ----------------
ui <- navbarPage(
  title = "GBM Network Dashboard: Phase 0 test",
  id = "tabs",
  
  tabPanel("1. Load data",
           fluidRow(
             column(6,
                    h4("Load the processed data file"),
                    p("Select tcga_gbm_rna_v<version>.rds from GBM_Network/processed/ on the lab drive.",
                      "Your browser reads the file locally; it is not uploaded to any server."),
                    fileInput("rds", NULL, accept = ".rds", buttonLabel = "Choose .rds file"),
                    p("Or test without the drive:"),
                    actionButton("demo", "Use synthetic demo data")
             ),
             column(6, h4("Loaded data"), verbatimTextOutput("data_summary"))
           )
  ),
  
  tabPanel("2. Kaplan-Meier test",
           sidebarLayout(
             sidebarPanel(
               textInput("gene", "Gene symbol", value = "KCNH2"),
               selectInput("split", "Split",
                           choices = stats::setNames(split_defs$id, split_defs$label),
                           selected = "Median"),
               actionButton("run_km", "Draw Kaplan-Meier", class = "btn-primary"),
               br(), br(), textOutput("km_msg")
             ),
             mainPanel(plotOutput("km_plot", height = "520px"))
           )
  ),
  
  tabPanel("3. Package check",
           p("Checks which packages the full dashboard needs are available in this browser.",
             "Missing packages are fetched from the WebAssembly repositories, so the first run can take several minutes."),
           actionButton("run_pkg", "Run package check", class = "btn-primary"),
           br(), br(), tableOutput("pkg_table")
  ),
  
  tabPanel("4. Speed test",
           p("Uses the gene from tab 2. Results show how long the slow steps take in the browser."),
           numericInput("perm_B", "Permutations to time", value = 200, min = 20, max = 5000, step = 20),
           actionButton("run_perm", "Time permutation p-value"),
           actionButton("run_welch", "Time genome-wide t-tests (base R)"),
           actionButton("run_limma", "Time limma (if available)"),
           br(), br(), tableOutput("speed_table")
  ),
  
  footer = div(style = "padding: 10px 15px; color: #777; font-size: 12px;",
               paste0(R.version.string, " | running in ",
                      if (in_browser()) "browser (webR)" else "desktop R"))
)

# ---------------- server ----------------
server <- function(input, output, session) {
  rv <- reactiveValues(data = NULL, source = NULL)
  
  # ---- 1. load data ----
  observeEvent(input$rds, {
    res <- withProgress(message = "Reading data file...", value = 0.3, {
      obj <- tryCatch(readRDS(input$rds$datapath), error = function(e) e)
      setProgress(0.8, message = "Validating...")
      obj
    })
    if (inherits(res, "error")) {
      showNotification(paste("Could not read file:", conditionMessage(res)),
                       type = "error", duration = NULL)
    } else {
      probs <- validate_processed(res)
      if (length(probs)) {
        showNotification(HTML(paste(probs, collapse = "<br>")), type = "error", duration = NULL)
      } else {
        rv$data <- res; rv$source <- input$rds$name
        showNotification("Data loaded.", type = "message")
      }
    }
  })
  
  observeEvent(input$demo, {
    withProgress(message = "Generating synthetic data...", value = 0.5, {
      rv$data <- make_demo_data(); rv$source <- "synthetic demo data (not real patients)"
    })
    showNotification("Demo data ready.", type = "message")
  })
  
  output$data_summary <- renderText({
    d <- rv$data
    if (is.null(d)) return("No data loaded yet.")
    cl <- d$clinical; ok <- cl$os_valid %in% TRUE
    paste0("Source: ", rv$source,
           "\nVersion: ", d$build_info$version,
           "\nGenes: ", nrow(d$expr),
           "\nPatients: ", ncol(d$expr),
           "\nSurvival-valid: ", sum(ok), " (events: ", sum(cl$event[ok], na.rm = TRUE), ")",
           "\nTreatment: ", paste(names(table(cl$treatment)), table(cl$treatment),
                                  sep = "=", collapse = ", "))
  })
  
  # Shared: validated data + gene for tabs 2 and 4 (notifies and returns NULL on problems)
  get_gene_inputs <- function() {
    d <- rv$data
    if (is.null(d)) { showNotification("Load data first (tab 1).", type = "warning"); return(NULL) }
    r <- resolve_gene(input$gene, rownames(d$expr))
    if (is.null(r$gene)) { showNotification(r$msg, type = "warning"); return(NULL) }
    c(list(gene = r$gene), surv_inputs(d, r$gene))
  }
  
  # ---- 2. Kaplan-Meier ----
  km_result <- eventReactive(input$run_km, {
    d <- rv$data
    validate(need(!is.null(d), "Load data first (tab 1)."))
    r <- resolve_gene(input$gene, rownames(d$expr))
    validate(need(!is.null(r$gene), r$msg))
    s  <- surv_inputs(d, r$gene)
    sp <- split_defs[split_defs$id == input$split, ]
    t0 <- Sys.time()
    grp <- make_split(s$x, sp$prob)
    validate(need(length(unique(grp)) == 2,
                  "This split puts every patient in one group (too many tied values)."))
    p   <- logrank_p(s$time, s$event, grp)
    plt <- plot_km(s$time, s$event, grp, r$gene, sp$label, p)
    list(plot = plt, gene = r$gene, split = sp$label, n = table(grp),
         secs = as.numeric(difftime(Sys.time(), t0, units = "secs")))
  })
  
  output$km_plot <- renderPlot(km_result()$plot)
  output$km_msg  <- renderText({
    k <- km_result()
    sprintf("%s, %s: Low n = %d, High n = %d. Computed in %.2f s.",
            k$gene, k$split, k$n[["Low"]], k$n[["High"]], k$secs)
  })
  
  # ---- 3. package check ----
  pkg_results <- eventReactive(input$run_pkg, {
    n <- nrow(pkgs_to_check); out <- vector("list", n)
    withProgress(message = "Checking packages...", value = 0, {
      for (i in seq_len(n)) {
        setProgress((i - 1) / n, detail = pkgs_to_check$package[i])
        out[[i]] <- check_one_package(pkgs_to_check$package[i])
      }
    })
    res <- do.call(rbind, out)
    res$needed_for <- pkgs_to_check$needed_for
    res[, c("package", "needed_for", "status", "seconds")]
  })
  output$pkg_table <- renderTable(pkg_results())
  
  # ---- 4. speed tests ----
  speed <- reactiveVal(data.frame(test = character(), result = character(),
                                  seconds = numeric(), stringsAsFactors = FALSE))
  add_speed <- function(test, result, secs) {
    speed(rbind(speed(), data.frame(test = test, result = result, seconds = round(secs, 2),
                                    stringsAsFactors = FALSE)))
  }
  
  observeEvent(input$run_perm, {
    s <- get_gene_inputs(); if (is.null(s)) return()
    B <- max(20, as.integer(input$perm_B))
    t0 <- Sys.time()
    splits <- all_splits(s$x)
    obs <- min_split_p(s$time, s$event, splits)
    perm <- withProgress(message = "Running permutations...", value = 0, {
      perm_min_p(s$time, s$event, splits, B, progress = function(f) setProgress(f))
    })
    secs  <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    p_adj <- (1 + sum(perm <= obs)) / (B + 1)
    add_speed(sprintf("Permutation min-p, %s, B = %d", s$gene, B),
              sprintf("observed min p = %.3g; adjusted p = %.3g; est. %.0f s for B = 2000",
                      obs, p_adj, secs * 2000 / B),
              secs)
  })
  
  observeEvent(input$run_welch, {
    s <- get_gene_inputs(); if (is.null(s)) return()
    d <- rv$data; keep <- d$clinical$os_valid %in% TRUE
    grp <- make_split(s$x, 0.5)
    t0 <- Sys.time()
    res <- withProgress(message = "Running t-tests on all genes...", value = 0.5,
                        fast_welch(d$expr[, keep, drop = FALSE], grp))
    add_speed(sprintf("Welch t-tests, %d genes (median split of %s)", nrow(res), s$gene),
              sprintf("%d genes with p < 0.05 (unadjusted)", sum(res$p < 0.05, na.rm = TRUE)),
              as.numeric(difftime(Sys.time(), t0, units = "secs")))
  })
  
  observeEvent(input$run_limma, {
    lim <- "limma"   # kept in a variable so Shinylive doesn't try to bundle it
    if (!requireNamespace(lim, quietly = TRUE)) {
      showNotification("limma is not loaded. Run the package check (tab 3) first.", type = "warning")
      return()
    }
    s <- get_gene_inputs(); if (is.null(s)) return()
    d <- rv$data; keep <- d$clinical$os_valid %in% TRUE
    grp <- make_split(s$x, 0.5)
    t0 <- Sys.time()
    withProgress(message = "Running limma...", value = 0.5,
                 limma_benchmark(d$expr[, keep, drop = FALSE], grp))
    add_speed(sprintf("limma lmFit + eBayes, %d genes", nrow(d$expr)), "completed",
              as.numeric(difftime(Sys.time(), t0, units = "secs")))
  })
  
  output$speed_table <- renderTable(speed())
}

shinyApp(ui, server)