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
head_tags <- tags$head(
  tags$link(rel = "icon", type = "image/png", href = "emblem.png"),
  tags$link(rel = "preconnect", href = "https://fonts.googleapis.com"),
  tags$link(rel = "preconnect", href = "https://fonts.gstatic.com", crossorigin = NA),
  tags$link(rel = "stylesheet",
            href = "https://fonts.googleapis.com/css2?family=Atkinson+Hyperlegible:wght@400;700&family=Josefin+Sans:wght@300;400;600&display=swap"),
  tags$link(rel = "stylesheet", href = "theme.css"),
  tags$script(src = "neural.js"),
  tags$script(src = "busy.js")
)

ui <- navbarPage(
  title = tags$span(class = "brand",
                    tags$img(src = "logo-dark.png", alt = "Pointer Lab"),
                    tags$span(class = "brand-sub", "GBM Network")),
  windowTitle = "GBM Network Dashboard",
  id = "tabs",
  header = head_tags,
  
  tabPanel("Load data", value = "load",
           div(class = "hero",
               h1("Investigate a gene in glioblastoma"),
               p(class = "lead",
                 "Load the processed TCGA-GBM data, choose a gene, and see how its expression relates to overall survival.")
           ),
           fluidRow(
             column(7, div(class = "well",
                           h4("Load the data"),
                           p(class = "muted",
                             "Choose tcga_gbm_rna_v<version>.rds from GBM_Network/processed/ on the lab drive.",
                             "Your browser reads the file on this computer; nothing is uploaded."),
                           fileInput("rds", NULL, accept = ".rds", buttonLabel = "Choose file",
                                     placeholder = "No file chosen", width = "100%"),
                           div(class = "or-line", "No drive access right now?"),
                           actionButton("demo", "Use demo data")
             )),
             column(5, div(class = "well", h4("Loaded data"), uiOutput("data_summary")))
           )
  ),
  
  tabPanel("Kaplan-Meier", value = "km",
           sidebarLayout(
             sidebarPanel(
               textInput("gene", "Gene symbol", value = "EGFR"),
               selectInput("split", "Split",
                           choices = stats::setNames(split_defs$id, split_defs$label),
                           selected = "Median"),
               actionButton("run_km", "Draw Kaplan-Meier curve", class = "btn-primary"),
               br(), br(), p(class = "muted", textOutput("km_msg", inline = TRUE))
             ),
             mainPanel(uiOutput("km_area"))
           )
  ),
  
  tabPanel("Package check", value = "pkgs",
           div(class = "well",
               h4("Which packages work in this browser"),
               p(class = "muted",
                 "Checks the packages the full dashboard needs. Missing ones are fetched from the",
                 "WebAssembly repositories, so the first run can take several minutes."),
               actionButton("run_pkg", "Run package check", class = "btn-primary"),
               br(), br(), tableOutput("pkg_table")
           )
  ),
  
  tabPanel("Speed test", value = "speed",
           div(class = "well",
               h4("How long the slow steps take"),
               p(class = "muted", "Uses the gene from the Kaplan-Meier tab."),
               numericInput("perm_B", "Permutations to time", value = 200, min = 20, max = 5000, step = 20),
               actionButton("run_perm", "Time permutation p-value"), " ",
               actionButton("run_welch", "Time genome-wide t-tests"), " ",
               actionButton("run_limma", "Time limma"),
               br(), br(), tableOutput("speed_table")
           )
  ),
  
  footer = div(class = "app-footer",
               paste0("Pointer Lab | ", R.version.string, " | running in ",
                      if (in_browser()) "your browser (webR)" else "desktop R"))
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
      rv$data <- make_demo_data(); rv$source <- "Demo data (synthetic, not real patients)"
    })
    showNotification("Demo data loaded.", type = "message")
  })
  
  output$data_summary <- renderUI({
    d <- rv$data
    if (is.null(d)) return(p(class = "muted", "Nothing loaded yet. Choose a file or use the demo data."))
    cl <- d$clinical; ok <- cl$os_valid %in% TRUE
    tx <- table(cl$treatment)
    tags$dl(class = "data-facts",
            tags$dt("Source"),   tags$dd(rv$source),
            tags$dt("Version"),  tags$dd(d$build_info$version),
            tags$dt("Genes"),    tags$dd(format(nrow(d$expr), big.mark = ",")),
            tags$dt("Patients"), tags$dd(ncol(d$expr)),
            tags$dt("With survival data"),
            tags$dd(sprintf("%d (%d deaths)", sum(ok), sum(cl$event[ok], na.rm = TRUE))),
            tags$dt("Treatment"), tags$dd(paste(names(tx), tx, sep = ": ", collapse = "; "))
    )
  })
  
  # Shared: validated data + gene for tabs 2 and 4 (notifies and returns NULL on problems)
  get_gene_inputs <- function() {
    d <- rv$data
    if (is.null(d)) { showNotification("Load data first on the Load data tab.", type = "warning"); return(NULL) }
    r <- resolve_gene(input$gene, rownames(d$expr))
    if (is.null(r$gene)) { showNotification(r$msg, type = "warning"); return(NULL) }
    c(list(gene = r$gene), surv_inputs(d, r$gene))
  }
  
  # ---- 2. Kaplan-Meier ----
  km_result <- eventReactive(input$run_km, {
    d <- rv$data
    validate(need(!is.null(d), "Load data first on the Load data tab."))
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
  
  output$km_area <- renderUI({
    if (input$run_km == 0)
      return(div(class = "empty-state", "Choose a gene and a split, then draw the Kaplan-Meier curve."))
    km_result()   # surfaces validation messages (missing data, unknown gene) here
    div(class = "plate", plotOutput("km_plot", height = "520px"))
  })
  output$km_plot <- renderPlot(km_result()$plot, bg = "white")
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
      showNotification("limma is not loaded. Run the package check first.", type = "warning")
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