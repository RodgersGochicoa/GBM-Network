# ============================================================
# GBM Network Dashboard (Pointer Lab)
# Runs in the browser via Shinylive (webR). One gene at a time:
# cutoff scan -> selected split -> expression -> pathways -> Verhaak.
# ============================================================
library(shiny)
library(ggplot2)
library(survival)

# Shiny auto-loads R/; this is a fallback in case the runtime does not.
if (!exists("make_split", mode = "function")) {
  for (f in list.files("R", pattern = "\\.R$", full.names = TRUE)) source(f, local = FALSE)
}
options(shiny.maxRequestSize = 500 * 1024^2)

ANALYSIS_TABS <- c("scan", "split", "expr", "path", "verhaak", "meth", "mirna")
ENABLED_COHORTS <- c("GBM", "Demo")   # add "LGG" once its grade/subgroup handling is written
DE_FDR <- 0.05
DE_LFC <- 1

cohort_label <- function(k) ifelse(k %in% c("GBM", "LGG"), paste0("TCGA-", k), k)

resolve_gene <- function(gene, genes) {
  g <- trimws(gene)
  hit <- genes[toupper(genes) == toupper(g)]
  if (length(hit)) return(list(gene = hit[1], msg = NULL))
  sugg <- utils::head(agrep(g, genes, value = TRUE, max.distance = 1), 5)
  list(gene = NULL,
       msg = paste0("Gene '", g, "' isn't in this data.",
                    if (length(sugg)) paste0(" Did you mean ", paste(sugg, collapse = ", "), "?") else ""))
}

# ======================= UI =======================
head_tags <- tags$head(
  tags$link(rel = "icon", type = "image/png", href = "emblem.png"),
  tags$link(rel = "preconnect", href = "https://fonts.googleapis.com"),
  tags$link(rel = "preconnect", href = "https://fonts.gstatic.com", crossorigin = NA),
  tags$link(rel = "stylesheet",
            href = "https://fonts.googleapis.com/css2?family=Atkinson+Hyperlegible:wght@400;700&family=Josefin+Sans:wght@300;400;600&display=swap"),
  tags$link(rel = "stylesheet", href = "theme.css"),
  tags$script(src = "neural.js"),
  tags$script(src = "busy.js"),
  tags$script(src = "app.js")
)

analysis_bar <- conditionalPanel(
  condition = "['scan','split','expr','path','verhaak','meth','mirna'].indexOf(input.tabs) > -1",
  div(class = "analysis-bar",
      div(class = "bar-cohort", uiOutput("cohort_switch")),
      div(class = "bar-gene",
          textInput("gene", "Gene", value = "EGFR", placeholder = "Gene symbol"),
          actionButton("analyze", "Analyze", class = "btn-primary")),
      div(class = "segmented",
          radioButtons("split", "Split", inline = TRUE, selected = "Median",
                       choices = stats::setNames(split_defs$id, split_defs$label))),
      div(class = "bar-status", uiOutput("bar_status", inline = TRUE)),
      div(class = "bar-download", actionButton("dl_all", "Download figures (PDF)", class = "btn-default"))
  )
)

ui <- navbarPage(
  title = tags$span(class = "brand",
                    tags$img(src = "logo-dark.png", alt = "Pointer Lab"),
                    tags$span(class = "brand-sub", "GBM Network")),
  windowTitle = "GBM Network Dashboard",
  id = "tabs", collapsible = TRUE,
  header = tagList(head_tags, analysis_bar),
  
  # ---------- data ----------
  tabPanel("Data", value = "data",
           div(class = "hero",
               h1("Investigate a gene in glioblastoma"),
               p(class = "lead",
                 "Load the processed TCGA-GBM data, choose a gene, and see how its expression relates to overall survival.")
           ),
           fluidRow(
             column(7, pl_card("Load the data",
                               p(class = "muted",
                                 "From GBM_Network/processed/ on the lab drive, choose tcga_gbm_rna_v<version>.rds.",
                                 "Add tcga_gbm_meth_v<version>.rds and tcga_gbm_mirna_v<version>.rds too (hold Ctrl to select several)",
                                 "for the Methylation and miRNA tabs. Your browser reads the files on this computer; nothing is uploaded."),
                               fileInput("rds", NULL, accept = ".rds", multiple = TRUE, buttonLabel = "Choose files",
                                         placeholder = "No file chosen", width = "100%"),
                               div(class = "or-line", "No drive access right now?"),
                               actionButton("demo", "Use demo data")
             )),
             column(5, pl_card("Loaded data", uiOutput("data_summary")))
           )
  ),
  
  # ---------- cutoff scan ----------
  tabPanel("Cutoff scan", value = "scan",
           pl_card("Survival at each cutoff",
                   subtitle = "Each panel splits patients at a different expression cutoff. High is at or above the cutoff; Low is below it.",
                   plate("scan_km", "340px")),
           fluidRow(
             column(8, pl_card("Cutoff comparison",
                               uiOutput("scan_table"),
                               div(class = "note-caution", p(
                                 tags$strong("Picking the best of five cutoffs inflates significance."),
                                 " Holm corrects across the five splits. The permutation p compares each result with the best",
                                 " p-value found in shuffled survival data. The continuous model needs no cutoff and is the safest reference.")),
                               actionButton("perm_more", "Refine with 2,000 permutations", class = "btn-default btn-sm")
             )),
             column(4, pl_card("Continuous expression",
                               subtitle = "Hazard ratio per 1-unit increase in log2(TPM+1). No cutoff involved.",
                               uiOutput("cont_cox")))
           )
  ),
  
  # ---------- selected split ----------
  tabPanel("Selected split", value = "split",
           fluidRow(
             column(5, pl_card("Expression by group", plate("violin", "470px"))),
             column(7, pl_card("Overall survival", plate("km_main", "470px")))
           ),
           fluidRow(
             column(7, pl_card("Cox proportional hazards",
                               subtitle = "Hazard ratio for the gene; the reference group is Low. PH p tests the proportional-hazards assumption (below 0.05 suggests it may not hold).",
                               uiOutput("cox_table"))),
             column(5, pl_card("Adjusted model",
                               subtitle = "Age, sex and treatment. Treatment reference: Combination Therapy.",
                               plate("forest", "380px")))
           )
  ),
  
  # ---------- expression ----------
  tabPanel("Expression", value = "expr",
           fluidRow(
             column(7, pl_card("Volcano plot",
                               subtitle = "Welch t-test with Benjamini-Hochberg FDR (limma in the full release). Circled: the query gene.",
                               plate("volcano", "480px"))),
             column(5, pl_card("Differentially expressed genes", uiOutput("de_counts"), uiOutput("de_top")))
           ),
           pl_card("Top genes across patients",
                   subtitle = "The 25 most up- and 25 most down-regulated genes by t-statistic; each row z-scored for display.",
                   plate("heatmap", "720px"), uiOutput("heatmap_legend"))
  ),
  
  # ---------- pathways ----------
  tabPanel("Pathways", value = "path",
           fluidRow(
             column(7, pl_card("Hallmark pathways",
                               subtitle = "Preranked GSEA on the t-statistic with 500 gene-set permutations. The query gene is left out of the ranking.",
                               plate("gsea_lolli", "480px"))),
             column(5, pl_card("Enrichment curve", uiOutput("pathway_picker"), plate("gsea_curve", "380px")))
           ),
           pl_card("All pathways", uiOutput("gsea_table"))
  ),
  
  # ---------- Verhaak ----------
  tabPanel("Verhaak subtype", value = "verhaak",
           fluidRow(
             column(6, pl_card("Subtype composition", plate("vh_comp", "420px"))),
             column(6, pl_card("Subtype scores", plate("vh_scores", "420px")))
           ),
           fluidRow(
             column(7, pl_card("Survival within each subtype", plate("vh_km", "380px"))),
             column(5, pl_card("Is the gene independent of subtype?",
                               subtitle = "Likelihood-ratio test: does adding the gene improve a Cox model that already has subtype and the clinical covariates?",
                               uiOutput("vh_lrt")))
           )
  ),
  
  # ---------- methylation ----------
  tabPanel("Methylation", value = "meth",
           uiOutput("meth_status"),
           fluidRow(
             column(5, pl_card("Promoter methylation of the gene", plate("meth_violin", "430px"))),
             column(7, pl_card("Methylation vs expression",
                               subtitle = "Each point is a patient with both measurements; groups come from the RNA split.",
                               plate("meth_scatter", "430px")))
           ),
           fluidRow(
             column(7, pl_card("Differentially methylated promoters",
                               subtitle = "Gene-level promoter methylation (mean of single-gene TSS200, TSS1500, 1st exon and 5' UTR probes on the 450k array). Welch t-test on M-values; effect shown as delta beta.",
                               plate("meth_volcano", "480px"))),
             column(5, pl_card("Methylation-driven candidates",
                               subtitle = "Differentially methylated, inversely correlated with the gene's own expression (r < -0.4, FDR < 0.10), and changing in the opposite direction to its RNA.",
                               uiOutput("meth_counts"), uiOutput("meth_mdg")))
           ),
           pl_card("Top promoters across patients", subtitle = "The 20 most hyper- and hypomethylated promoters; rows z-scored for display.",
                   plate("meth_heatmap", "640px"))
  ),
  
  # ---------- miRNA ----------
  tabPanel("miRNA", value = "mirna",
           uiOutput("mirna_status"),
           fluidRow(
             column(7, pl_card("Differentially expressed miRNAs",
                               subtitle = "Read counts, filtered to miRNAs with at least 1 CPM in 10% of patients. limma-voom when available in the browser, otherwise Welch on log-CPM (named in the figure).",
                               plate("mirna_volcano", "480px"))),
             column(5, pl_card("Strongest miRNAs", uiOutput("mirna_top")))
           ),
           fluidRow(
             column(6, pl_card("miRNAs that track the gene",
                               subtitle = "Negative correlation with the gene's mRNA marks candidate regulators; it is not evidence of targeting.",
                               plate("mirna_cor", "480px"))),
             column(6, pl_card("Top miRNAs across patients", plate("mirna_heatmap", "480px")))
           )
  ),
  
  navbarMenu("Coming soon",
             tabPanel("snRNA-seq", value = "soon_sn",
                      coming_soon("snRNA-seq", "Single-nucleus expression for glioblastoma: which cell populations express the gene, and how they differ between high and low tumours.")),
             tabPanel("TCGA-LGG", value = "soon_lgg",
                      coming_soon("TCGA-LGG", "Lower-grade glioma, with grade and molecular subgroups (IDH, 1p/19q) as covariates.")),
             tabPanel("External cohorts", value = "soon_ext",
                      coming_soon("External cohorts", "GLASS and CGGA: does the gene's survival association hold in independent glioma cohorts?"))
  ),
  
  navbarMenu("Diagnostics",
             tabPanel("Package check", value = "pkgs",
                      pl_card("Which packages work in this browser",
                              subtitle = "Missing packages are fetched from the WebAssembly repositories, so the first run can take several minutes.",
                              actionButton("run_pkg", "Run package check", class = "btn-primary"),
                              br(), br(), tableOutput("pkg_table"))),
             tabPanel("Speed test", value = "speed",
                      pl_card("How long the slow steps take", subtitle = "Uses the gene in the analysis bar.",
                              numericInput("perm_B", "Permutations to time", value = 200, min = 20, max = 5000, step = 20),
                              actionButton("run_perm", "Time permutation p-value"), " ",
                              actionButton("run_welch", "Time genome-wide t-tests"), " ",
                              actionButton("run_limma", "Time limma"),
                              br(), br(), tableOutput("speed_table")))
  ),
  
  footer = div(class = "app-footer",
               paste0("Pointer Lab | ", R.version.string, " | running in ",
                      if (in_browser()) "your browser (webR)" else "desktop R"))
)

# ======================= server =======================
server <- function(input, output, session) {
  # rv$cohorts holds every loaded cohort; rv$data is the active one
  rv <- reactiveValues(cohorts = list(), sources = list(), active = NULL, data = NULL, source = NULL,
                       omics = list(), omics_src = list())
  gene_sel <- reactiveVal(NULL)
  perm_B   <- reactiveVal(500)
  
  cohort_key <- function(obj) {
    k <- obj$build_info$cohort
    if (is.null(k) || !nzchar(k)) "GBM" else if (toupper(k) %in% c("GBM", "LGG")) toupper(k) else k
  }
  
  # Make a loaded cohort the active one; keep the current gene if it exists there
  activate <- function(k) {
    obj <- rv$cohorts[[k]]
    rv$active <- k; rv$data <- obj; rv$source <- rv$sources[[k]]
    session$sendCustomMessage("gene-list", unname(rownames(obj$expr)))
    g <- resolve_gene(input$gene, rownames(obj$expr))$gene
    if (is.null(g) && "EGFR" %in% rownames(obj$expr)) g <- "EGFR"
    if (!is.null(g)) updateTextInput(session, "gene", value = g)
    gene_sel(g); perm_B(500)
  }
  
  observeEvent(input$rds, {
    files <- input$rds; loaded <- character(); loaded_omics <- character()
    for (i in seq_len(nrow(files))) {
      res <- withProgress(message = paste("Reading", files$name[i]), value = 0.3, {
        obj <- tryCatch(readRDS(files$datapath[i]), error = function(e) e)
        setProgress(0.8, message = "Checking the file")
        obj
      })
      if (inherits(res, "error")) {
        showNotification(paste0("Couldn't read ", files$name[i], ": ", conditionMessage(res)),
                         type = "error", duration = NULL)
        next
      }
      mod <- res$build_info$modality
      if (!is.null(mod) && mod %in% c("methylation", "mirna")) {
        probs <- validate_omics(res)
        if (length(probs)) {
          showNotification(paste0(files$name[i], ": ", paste(probs, collapse = " ")), type = "error", duration = NULL)
          next
        }
        rv$omics[[mod]] <- res; rv$omics_src[[mod]] <- files$name[i]
        loaded_omics <- c(loaded_omics, mod)
        next
      }
      probs <- validate_processed(res)
      if (length(probs)) {
        showNotification(HTML(paste0(files$name[i], ":<br>", paste(probs, collapse = "<br>"))),
                         type = "error", duration = NULL)
        next
      }
      k <- cohort_key(res)
      if (!k %in% ENABLED_COHORTS) {
        showNotification(sprintf("%s isn't enabled in the dashboard yet.", cohort_label(k)),
                         type = "warning", duration = NULL)
        next
      }
      rv$cohorts[[k]] <- res; rv$sources[[k]] <- files$name[i]
      loaded <- c(loaded, k)
    }
    if (length(loaded_omics))
      showNotification(paste0("Loaded ", paste(ifelse(loaded_omics == "methylation", "methylation", "miRNA"),
                                               collapse = " and "), " data."), type = "message")
    if (!length(loaded)) return()
    activate(if ("GBM" %in% loaded) "GBM" else loaded[1])
    showNotification(paste0("Loaded ", paste(cohort_label(loaded), collapse = " and "), "."), type = "message")
    updateNavbarPage(session, "tabs", selected = "scan")
  })
  
  observeEvent(input$demo, {
    obj <- withProgress(message = "Generating demo data", value = 0.5, make_demo_data())
    rv$cohorts[["Demo"]] <- obj; rv$sources[["Demo"]] <- "Synthetic, not real patients"
    activate("Demo")
    showNotification("Demo data loaded.", type = "message")
    updateNavbarPage(session, "tabs", selected = "scan")
  })
  
  output$cohort_switch <- renderUI({
    ks <- names(rv$cohorts)
    if (!length(ks)) return(NULL)
    if (length(ks) == 1)
      return(div(class = "form-group", tags$label(class = "control-label", "Cohort"),
                 div(class = "cohort-single", cohort_label(ks))))
    div(class = "segmented",
        radioButtons("cohort", "Cohort", inline = TRUE, selected = rv$active,
                     choices = stats::setNames(ks, cohort_label(ks))))
  })
  
  observeEvent(input$cohort, {
    if (!identical(input$cohort, rv$active) && input$cohort %in% names(rv$cohorts)) {
      prev <- gene_sel()
      activate(input$cohort)
      if (!is.null(prev) && !is.null(gene_sel()) && !identical(prev, gene_sel()))
        showNotification(sprintf("%s isn't in %s; showing %s instead.", prev,
                                 cohort_label(input$cohort), gene_sel()), type = "warning")
    }
  }, ignoreInit = TRUE)
  
  output$data_summary <- renderUI({
    ks <- names(rv$cohorts); om <- names(rv$omics)
    if (!length(ks) && !length(om)) return(p(class = "muted", "Nothing loaded yet. Choose a file or use the demo data."))
    tagList(
      lapply(ks, function(k) div(class = "cohort-block",
                                 h5(class = "cohort-name", cohort_label(k),
                                    if (identical(k, rv$active)) span(class = "cohort-active", "In use")),
                                 cohort_facts(rv$cohorts[[k]], rv$sources[[k]]))),
      lapply(om, function(mod) {
        x <- rv$omics[[mod]]; is_m <- mod == "methylation"
        div(class = "cohort-block",
            h5(class = "cohort-name", if (is_m) "Methylation (450k)" else "miRNA-seq"),
            tags$dl(class = "data-facts",
                    tags$dt("File"), tags$dd(rv$omics_src[[mod]]),
                    tags$dt("Version"), tags$dd(x$build_info$version),
                    tags$dt(if (is_m) "Genes (promoter)" else "miRNAs"),
                    tags$dd(format(nrow(if (is_m) x$meth_gene else x$counts), big.mark = ",")),
                    tags$dt("Patients"), tags$dd(ncol(if (is_m) x$meth_gene else x$counts))))
      }))
  })
  
  cohort_facts <- function(d, source) {
    cl <- d$clinical; ok <- cl$os_valid %in% TRUE; tx <- table(cl$treatment)
    tags$dl(class = "data-facts",
            tags$dt("File"),     tags$dd(source),
            tags$dt("Version"),  tags$dd(d$build_info$version),
            tags$dt("Genes"),    tags$dd(format(nrow(d$expr), big.mark = ",")),
            tags$dt("Patients"), tags$dd(ncol(d$expr)),
            tags$dt("With survival data"),
            tags$dd(sprintf("%d (%d deaths)", sum(ok), sum(cl$event[ok], na.rm = TRUE))),
            tags$dt("Treatment"), tags$dd(paste(names(tx), tx, sep = ": ", collapse = "; ")),
            tags$dt("Verhaak calls"), tags$dd(if (is.null(d$verhaak)) "Not in file" else "Included"),
            tags$dt("Grade"), tags$dd(if (is.null(cl$grade)) "Not recorded" else
              paste(names(table(cl$grade)), table(cl$grade), sep = ": ", collapse = "; ")),
            tags$dt("Gene sets"), tags$dd(if (is.null(d$gene_sets)) "Not in file" else
              sprintf("%d Hallmark sets", length(d$gene_sets)))
    )
  }
  
  observeEvent(input$analyze, {
    d <- rv$data
    if (is.null(d)) { showNotification("Load data first on the Data tab.", type = "warning"); return() }
    r <- resolve_gene(input$gene, rownames(d$expr))
    if (is.null(r$gene)) { showNotification(r$msg, type = "warning"); return() }
    updateTextInput(session, "gene", value = r$gene)
    gene_sel(r$gene); perm_B(500)
    if (!(input$tabs %in% ANALYSIS_TABS)) updateNavbarPage(session, "tabs", selected = "scan")
  })
  
  # ---------- core reactives ----------
  base <- reactive({
    d <- rv$data
    validate(need(!is.null(d), "Load data on the Data tab to begin."),
             need(!is.null(gene_sel()), "Enter a gene and select Analyze."))
    g <- gene_sel()
    # Every patient with RNA-seq is kept: cutoffs and expression analyses use all of them.
    # Survival is set to NA where it is missing, so KM / log-rank / Cox drop only those patients.
    keep  <- rep(TRUE, ncol(d$expr))
    cl    <- d$clinical
    os_ok <- cl$os_valid %in% TRUE
    df <- data.frame(patient_id = cl$patient_id,
                     time  = ifelse(os_ok, cl$OS, NA_real_),
                     event = ifelse(os_ok, cl$event, NA_integer_),
                     expr = as.numeric(d$expr[g, ]), age = cl$age,
                     sex = droplevels(as.factor(cl$sex)),
                     treatment = droplevels(as.factor(cl$treatment)), stringsAsFactors = FALSE)
    df$os_ok <- os_ok
    # merge treatment groups too small to estimate (< 5 patients) with None/Unknown
    tx <- as.character(df$treatment); small <- names(which(table(tx) < 5))
    if (length(small)) {
      tx[tx %in% c(small, "None/Unknown")] <- "Other or unknown"
      df$treatment <- droplevels(factor(tx, levels = c(levels(df$treatment), "Other or unknown")))
    }
    if (!is.null(cl$grade)) df$grade <- droplevels(as.factor(cl$grade))
    vh <- verhaak_for_gene(d, g)
    if (!is.null(vh))
      df$subtype <- droplevels(factor(vh$subtype[match(df$patient_id, vh$patient_id)],
                                      levels = subtype_names))
    list(gene = g, df = df, keep = keep, vh = vh,
         loo = !is.null(d$verhaak_loo) && !is.null(d$verhaak_loo[[g]]))
  })
  
  scan_r <- reactive(scan_splits(base()$df))
  
  perm_r <- reactive({
    b <- base(); B <- perm_B(); set.seed(1); ok <- b$df$os_ok
    splits <- lapply(all_splits(b$df$expr), function(g) g[ok])
    withProgress(message = sprintf("Running %s permutations", format(B, big.mark = ",")), value = 0,
                 perm_min_p(b$df$time[ok], b$df$event[ok], splits, B, progress = function(f) setProgress(f)))
  })
  observeEvent(input$perm_more, perm_B(2000))
  
  sel <- reactive({
    b <- base(); sp <- split_defs[split_defs$id == input$split, ]
    req(nrow(sp) == 1)
    df <- b$df; df$group <- make_split(df$expr, sp$prob)
    validate(need(length(unique(df$group)) == 2,
                  "This split puts every patient in one group (too many tied values). Choose another split."))
    list(gene = b$gene, split = sp, df = df,
         cutoff = stats::quantile(df$expr, sp$prob, names = FALSE),
         p = logrank_p(df$time, df$event, df$group))
  })
  
  output$bar_status <- renderUI({
    if (is.null(rv$data)) return(span(class = "bar-fact", "No data loaded"))
    if (is.null(gene_sel())) return(span(class = "bar-fact", "Choose a gene"))
    b <- base(); s <- tryCatch(sel(), error = function(e) NULL)
    tagList(
      span(class = "bar-fact gene", b$gene),
      span(class = "bar-fact", sprintf("%d patients (%d with survival), %d deaths",
                                       nrow(b$df), sum(b$df$os_ok), sum(b$df$event, na.rm = TRUE))),
      if (!is.null(s)) span(class = "bar-fact",
                            sprintf("%d low, %d high", sum(s$df$group == "Low"), sum(s$df$group == "High")))
    )
  })
  
  # ---------- cutoff scan ----------
  
  output$scan_table <- renderUI({
    sc <- scan_r(); pm <- perm_r()
    sc$p_perm <- perm_adjust(sc$p_logrank, pm)
    tbl <- data.frame(Split = sc$label, `Low n` = sc$n_low, `High n` = sc$n_high,
                      `HR (95% CI)` = fmt_hr(sc$HR, sc$lower, sc$upper),
                      `Log-rank p` = fmt_p(sc$p_logrank), `Holm p` = fmt_p(sc$p_holm),
                      `Permutation p` = fmt_p(sc$p_perm), check.names = FALSE)
    tagList(
      result_table(tbl, row_class = ifelse(sc$id == input$split, "is-current", ""),
                   sig = list(`Log-rank p` = sc$p_logrank, `Holm p` = sc$p_holm, `Permutation p` = sc$p_perm)),
      p(class = "table-note", sprintf(paste(
        "Cutoffs and n use all %d patients with RNA-seq; survival statistics use the %d with follow-up.",
        "Highlighted: the split chosen in the bar above. Lowest raw p: %s. Permutation p from %s shuffles."),
        nrow(base()$df), sum(base()$df$os_ok),
        sc$label[which.min(sc$p_logrank)], format(length(pm), big.mark = ",")))
    )
  })
  
  output$cont_cox <- renderUI({
    df <- base()$df
    clin <- covars_present(df, CLIN_VARS)
    rows <- list(Unadjusted = cox_term(fit_cox(df, "expr"), "^expr$", ph = FALSE))
    rows[[clin_label(clin)]] <- cox_term(fit_cox(df, paste(c("expr", clin), collapse = " + ")),
                                         "^expr$", ph = FALSE)
    if ("subtype" %in% names(df))
      rows[["+ Verhaak subtype"]] <- cox_term(fit_cox(df, paste(c("expr", clin, "subtype"), collapse = " + ")),
                                              "^expr$", ph = FALSE)
    div(lapply(names(rows), function(nm) {
      r <- rows[[nm]]
      div(class = "hr-row",
          span(class = "hr-model", nm),
          span(class = "hr-val", fmt_hr(r$HR, r$lower, r$upper)),
          span(class = paste("hr-p", if (!is.na(r$p) && r$p < 0.05) "sig"), fmt_pe(r$p)))
    }))
  })
  
  # ---------- selected split ----------
  cox_r <- reactive(cox_models(sel()$df))
  output$cox_table <- renderUI({
    cr <- cox_r()
    tbl <- data.frame(Expression = ifelse(cr$variable == "Binary", "High vs low", "Per log2 unit"),
                      Model = cr$model, `HR (95% CI)` = fmt_hr(cr$HR, cr$lower, cr$upper),
                      p = fmt_p(cr$p), n = cr$n, Deaths = cr$events, `PH p` = fmt_p(cr$ph_p),
                      check.names = FALSE)
    result_table(tbl, num_cols = c("HR (95% CI)", "p", "n", "Deaths", "PH p"), sig = list(p = cr$p))
  })
  
  
  # ---------- expression ----------
  de_r <- reactive({
    s <- sel(); b <- base()
    withProgress(message = "Comparing expression across all genes", value = 0.5,
                 de_table(rv$data$expr[, b$keep, drop = FALSE], s$df$group))
  })
  
  output$de_counts <- renderUI({
    cat <- classify_de(de_r(), DE_FDR, DE_LFC)
    tagList(
      div(class = "stat-pair",
          div(class = "stat", span(class = "stat-num up", sum(cat == "Up")),
              span(class = "stat-label", "higher in the High group")),
          div(class = "stat", span(class = "stat-num down", sum(cat == "Down")),
              span(class = "stat-label", "lower in the High group"))),
      p(class = "table-note", sprintf("FDR < %.2f and |log2FC| > %g", DE_FDR, DE_LFC))
    )
  })
  
  output$de_top <- renderUI({
    res <- de_r(); res$cat <- classify_de(res, DE_FDR, DE_LFC)
    up <- res[res$cat == "Up", ];   up <- utils::head(up[order(up$FDR), ], 6)
    dn <- res[res$cat == "Down", ]; dn <- utils::head(dn[order(dn$FDR), ], 6)
    top <- rbind(up, dn)
    if (!nrow(top)) return(p(class = "muted", "No genes pass both thresholds for this split."))
    tbl <- data.frame(Gene = top$gene, Direction = ifelse(top$cat == "Up", "Up", "Down"),
                      log2FC = sprintf("%.2f", top$logFC), FDR = fmt_p(top$FDR), check.names = FALSE)
    tagList(h4(style = "margin-top: 8px;", "Strongest genes"), result_table(tbl, num_cols = c("log2FC", "FDR")))
  })
  
  output$heatmap_legend <- renderUI({
    s <- sel(); dd <- s$df[order(s$df$group, s$df$expr), ]
    legend_chips(heatmap_tracks(dd, s$gene))
  })
  
  # ---------- pathways ----------
  gsea_r <- reactive({
    d <- rv$data
    validate(need(!is.null(d$gene_sets), "This data file has no gene sets. Rebuild it with the gene sets included."))
    res <- de_r(); st <- res$t; names(st) <- res$gene
    st <- st[is.finite(st) & names(st) != sel()$gene]
    set.seed(1)
    out <- withProgress(message = "Running pathway enrichment", value = 0,
                        run_gsea(st, d$gene_sets, B = 500, progress = function(f) setProgress(f)))
    validate(need(!is.null(out), "No gene set had between 15 and 500 genes in this data."))
    list(res = out, ranked = sort(st, decreasing = TRUE))
  })
  
  output$pathway_picker <- renderUI({
    g <- gsea_r()$res
    selectInput("pathway", "Pathway", width = "100%",
                choices = stats::setNames(g$pathway, pretty_pathway(g$pathway)), selected = g$pathway[1])
  })
  
  output$gsea_table <- renderUI({
    g <- gsea_r()$res
    tbl <- data.frame(Pathway = pretty_pathway(g$pathway), Genes = g$size,
                      NES = sprintf("%.2f", g$NES), p = fmt_p(g$p), FDR = fmt_p(g$FDR), check.names = FALSE)
    result_table(tbl, sig = list(FDR = g$FDR))
  })
  
  # ---------- Verhaak ----------
  vh_r <- reactive({
    s <- sel(); b <- base()
    validate(need("subtype" %in% names(s$df),
                  if (identical(rv$active, "LGG"))
                    "Verhaak subtypes are defined for glioblastoma, so this tab applies to TCGA-GBM only." else
                      "This data file has no Verhaak subtype calls."))
    df <- s$df[!is.na(s$df$subtype), ]
    list(df = df, vh = b$vh, loo = b$loo, gene = s$gene,
         assoc = verhaak_association(df$group, df$subtype), lrt = verhaak_lrt(df))
  })
  
  output$vh_lrt <- renderUI({
    v <- vh_r(); l <- v$lrt
    if (is.null(l)) return(p(class = "muted", "The models could not be fitted for this split."))
    verdict <- if (l$p < 0.05)
      sprintf("Yes. %s adds information beyond subtype and clinical factors.", v$gene) else
        sprintf("Not clearly. Adding %s does not significantly improve the model.", v$gene)
    tagList(
      p(class = "verdict", verdict),
      tags$dl(class = "facts",
              tags$dt("Likelihood-ratio test"),
              tags$dd(sprintf("chi-squared = %.2f, df = %d, %s", l$chisq, l$df, fmt_pe(l$p))),
              tags$dt("C-index without gene"), tags$dd(sprintf("%.3f", l$c_base)),
              tags$dt("C-index with gene"),    tags$dd(sprintf("%.3f", l$c_full)),
              tags$dt("Patients, deaths"),     tags$dd(sprintf("%d, %d", l$n, l$events)),
              tags$dt("Group vs subtype"),     tags$dd(paste0(v$assoc$test, ", ", fmt_pe(v$assoc$p)))
      ),
      if (isTRUE(v$loo)) p(class = "table-note", sprintf(
        "%s is in a Verhaak signature, so subtypes here were recomputed without it.", v$gene))
    )
  })
  
  
  # ---------- figure registry: screen, PNG and PDF all draw from here ----------
  fig_defs <- list(
    scan_km = list(title = "Survival at each cutoff", w = 13, h = 4.4,
                   make = function() plot_km_scan(base()$df, scan_r(), base()$gene)),
    violin = list(title = "Expression by group", w = 5.5, h = 6,
                  make = function() { s <- sel(); plot_violin(s$df, s$gene, s$cutoff, s$split$label) }),
    km_main = list(title = "Overall survival", w = 7.5, h = 7,
                   make = function() {
                     s <- sel(); sv <- s$df[s$df$os_ok, ]
                     hr <- cox_term(fit_cox(sv, "group"), "^groupHigh$", ph = FALSE)
                     plot_km_risk(sv, s$gene, s$split$label, s$p, hr)
                   }),
    forest = list(title = "Adjusted Cox model", w = 9, h = 5,
                  make = function() {
                    s <- sel(); clin <- covars_present(s$df, CLIN_VARS)
                    fit <- fit_cox(s$df, paste(c("group", clin), collapse = " + "))
                    validate(need(!is.null(fit), "The adjusted model could not be fitted."))
                    plot_forest(tidy_cox(fit, s$gene), "Adjusted Cox model")
                  }),
    volcano = list(title = "Volcano plot", w = 7, h = 6,
                   make = function() plot_volcano(de_r(), sel()$gene, DE_FDR, DE_LFC)),
    heatmap = list(title = "Top genes across patients", w = 10, h = 11,
                   make = function() {
                     s <- sel(); b <- base()
                     plot_heatmap(rv$data$expr[, b$keep, drop = FALSE], s$df, de_r(), s$gene)
                   },
                   make_export = function() {   # downloads get a drawn legend for the tracks
                     s <- sel(); b <- base(); dd <- s$df[order(s$df$group, s$df$expr), ]
                     stack_plots(list(plot_heatmap(rv$data$expr[, b$keep, drop = FALSE], s$df, de_r(), s$gene),
                                      plot_track_legend(heatmap_tracks(dd, s$gene))), heights = c(8, 1.6))
                   }),
    gsea_lolli = list(title = "Hallmark pathways", w = 9, h = 6,
                      make = function() plot_gsea_lollipop(gsea_r()$res, sel()$gene)),
    gsea_curve = list(title = "Enrichment curve", w = 7, h = 5,
                      make = function() {
                        g <- gsea_r()
                        pw <- if (!is.null(input$pathway) && input$pathway %in% g$res$pathway) input$pathway else g$res$pathway[1]
                        row <- g$res[g$res$pathway == pw, ]
                        plot_gsea_curve(gsea_curve(g$ranked, rv$data$gene_sets[[pw]]), pretty_pathway(pw), row$NES, row$FDR)
                      }),
    vh_comp = list(title = "Verhaak subtype composition", w = 6, h = 5.5,
                   make = function() { v <- vh_r(); plot_verhaak_composition(v$df, v$gene, v$assoc) }),
    vh_scores = list(title = "Verhaak signature scores", w = 9, h = 5,
                     make = function() { v <- vh_r(); plot_verhaak_scores(v$df, v$vh, v$gene) }),
    vh_km = list(title = "Survival within each subtype", w = 12, h = 4.6,
                 make = function() {
                   v <- vh_r(); p <- plot_km_by_subtype(v$df[v$df$os_ok, ], v$gene)
                   validate(need(!is.null(p), "Too few patients per subtype to compare."))
                   p
                 })
  )
  
  # ---------- methylation + miRNA ----------
  # Groups come from the RNA split on all patients, then subset to each modality
  omics_ids <- function(s, mat) intersect(s$df$patient_id, colnames(mat))
  
  omics_status <- function(mod, label, hint) renderUI({
    o <- rv$omics[[mod]]
    if (is.null(o)) return(div(class = "omics-status",
                               p(class = "omics-msg muted", paste0("Load ", hint, " on the Data tab to use this tab."))))
    s <- tryCatch(sel(), error = function(e) NULL)
    if (is.null(s)) return(NULL)
    ids <- omics_ids(s, if (mod == "methylation") o$meth_gene else o$counts)
    b <- balance_info(s$df$group[match(ids, s$df$patient_id)], label)
    div(class = paste("omics-status", b$level),
        div(class = "omics-counts", span(class = "stat-num", length(ids)),
            span(class = "stat-label", sprintf("of %d RNA-seq patients have %s data", nrow(s$df), label))),
        div(class = "omics-split", span(class = "chip-low", sprintf("%d Low", b$n_low)),
            span(class = "chip-high", sprintf("%d High", b$n_high))),
        if (nzchar(b$msg)) p(class = "omics-msg", b$msg))
  })
  output$meth_status  <- omics_status("methylation", "methylation", "tcga_gbm_meth_v<version>.rds")
  output$mirna_status <- omics_status("mirna", "miRNA", "tcga_gbm_mirna_v<version>.rds")
  
  meth_r <- reactive({
    m <- rv$omics$methylation
    validate(need(!is.null(m), "Load the methylation file on the Data tab."))
    s <- sel(); ids <- omics_ids(s, m$meth_gene)
    g <- s$df$group[match(ids, s$df$patient_id)]
    bal <- balance_info(g, "methylation")
    validate(need(bal$level != "blocked", bal$msg))
    B <- m$meth_gene[, ids, drop = FALSE]
    res <- withProgress(message = "Comparing promoter methylation", value = 0.4, meth_de(B, g))
    E <- rv$data$expr; cg <- intersect(rownames(B), rownames(E))
    list(ids = ids, g = g, bal = bal, B = B, gene = s$gene, res = res,
         expr_q = s$df$expr[match(ids, s$df$patient_id)],
         cor = rowcor_na(B[cg, , drop = FALSE], E[cg, ids, drop = FALSE]))
  })
  
  meth_gene_df <- function(m) {
    validate(need(m$gene %in% rownames(m$B),
                  paste(m$gene, "has no promoter probes on the 450k array after filtering.")))
    data.frame(group = m$g, beta = as.numeric(m$B[m$gene, ]), expr = m$expr_q)
  }
  
  output$meth_counts <- renderUI({
    m <- meth_r(); cls <- classify_meth(m$res)
    tagList(div(class = "stat-pair",
                div(class = "stat", span(class = "stat-num up", sum(cls == "Hyper")), span(class = "stat-label", "hypermethylated in High")),
                div(class = "stat", span(class = "stat-num down", sum(cls == "Hypo")), span(class = "stat-label", "hypomethylated in High"))),
            p(class = "table-note", sprintf("FDR < %.2f and |delta beta| >= %.2f", METH_FDR, METH_DB)))
  })
  
  output$meth_mdg <- renderUI({
    m <- meth_r(); x <- meth_driven(m$res, m$cor, de_r())
    if (!nrow(x)) return(p(class = "muted", "No genes meet all three criteria for this split."))
    x <- utils::head(x, 12)
    result_table(data.frame(Gene = x$gene, `Delta beta` = sprintf("%+.2f", x$delta_beta),
                            FDR = fmt_p(x$FDR), r = sprintf("%.2f", x$r),
                            Direction = ifelse(x$delta_beta > 0, "Hyper, RNA down", "Hypo, RNA up"),
                            check.names = FALSE),
                 num_cols = c("Delta beta", "FDR", "r"))
  })
  
  mirna_r <- reactive({
    m <- rv$omics$mirna
    validate(need(!is.null(m), "Load the miRNA file on the Data tab."))
    s <- sel(); ids <- omics_ids(s, m$counts)
    g <- s$df$group[match(ids, s$df$patient_id)]
    bal <- balance_info(g, "miRNA")
    validate(need(bal$level != "blocked", bal$msg))
    C <- mirna_filter(m$counts[, ids, drop = FALSE])
    de <- withProgress(message = "Comparing miRNA expression", value = 0.4, mirna_de(C, g))
    L <- mirna_logcpm(C); eq <- s$df$expr[match(ids, s$df$patient_id)]
    list(ids = ids, g = g, bal = bal, L = L, gene = s$gene, res = de$res, method = de$method,
         expr_q = eq, cr = mirna_gene_cor(L, eq))
  })
  
  output$mirna_top <- renderUI({
    x <- mirna_r(); r <- x$res; r$cls <- classify_mirna(r)
    top <- utils::head(r[r$cls != "NS", ][order(r$FDR[r$cls != "NS"]), ], 12)
    tagList(
      div(class = "stat-pair",
          div(class = "stat", span(class = "stat-num up", sum(r$cls == "Up")), span(class = "stat-label", "higher in High")),
          div(class = "stat", span(class = "stat-num down", sum(r$cls == "Down")), span(class = "stat-label", "lower in High"))),
      p(class = "table-note", sprintf("FDR < %.2f and |log2FC| > %g  |  %s", MIR_FDR, MIR_LFC, x$method)),
      if (nrow(top)) result_table(data.frame(miRNA = sub("^hsa-", "", top$mirna), log2FC = sprintf("%.2f", top$logFC),
                                             FDR = fmt_p(top$FDR), check.names = FALSE), num_cols = c("log2FC", "FDR"))
      else p(class = "muted", "No miRNAs pass both thresholds for this split."))
  })
  
  fig_defs <- c(fig_defs, list(
    meth_violin = list(title = "Promoter methylation of the gene", w = 5.5, h = 5.5,
                       make = function() { m <- meth_r(); plot_meth_violin(meth_gene_df(m), m$gene, m$bal) }),
    meth_scatter = list(title = "Methylation vs expression", w = 7, h = 5.5,
                        make = function() { m <- meth_r(); plot_meth_scatter(meth_gene_df(m), m$gene, m$bal) }),
    meth_volcano = list(title = "Differentially methylated promoters", w = 7.5, h = 6,
                        make = function() { m <- meth_r(); plot_meth_volcano(m$res, m$gene, m$bal) }),
    meth_heatmap = list(title = "Top promoters across patients", w = 10, h = 9,
                        make = function() { m <- meth_r(); plot_meth_heatmap(m$B, m$g, m$expr_q, m$res, m$gene, m$bal) }),
    mirna_volcano = list(title = "Differentially expressed miRNAs", w = 7.5, h = 6,
                         make = function() { x <- mirna_r(); plot_mirna_volcano(x$res, x$gene, x$bal, x$method) }),
    mirna_cor = list(title = "miRNAs that track the gene", w = 7, h = 6,
                     make = function() { x <- mirna_r(); plot_mirna_cor(x$cr, x$gene, length(x$ids)) }),
    mirna_heatmap = list(title = "Top miRNAs across patients", w = 9, h = 7,
                         make = function() { x <- mirna_r(); plot_mirna_heatmap(x$L, x$g, x$expr_q, x$res, x$gene, x$bal) })
  ))
  
  wm_footer <- function() {
    s <- sel()
    sprintf("%s | %s split | %s, data %s | generated %s | contact %s for unwatermarked figures",
            s$gene, s$split$label, cohort_label(rv$active), rv$data$build_info$version,
            format(Sys.Date()), WATERMARK_OWNER)
  }
  export_fig <- function(def) (if (!is.null(def$make_export)) def$make_export else def$make)()
  
  # Shinylive does not serve downloadHandler files, so files are sent to the
  # page as base64 and saved there by www/app.js ("download-file" handler).
  send_file <- function(path, name, mime) {
    bytes <- readBin(path, "raw", file.info(path)$size)
    session$sendCustomMessage("download-file",
                              list(name = name, mime = mime, data = jsonlite::base64_enc(bytes)))
  }
  export_failed <- function(e) showNotification(
    paste("The download could not be created:", conditionMessage(e)), type = "error", duration = NULL)
  
  for (fid in names(fig_defs)) local({
    id <- fid
    output[[id]] <- renderPlot({
      draw_fig(fig_defs[[id]]$make())
      if (WATERMARK_ON_SCREEN) draw_watermark(wm_main(), wm_footer())
    }, bg = "white")
    observeEvent(input[[paste0("dl_", id)]], {
      tryCatch({
        s <- sel(); def <- fig_defs[[id]]; tmp <- tempfile(fileext = ".png")
        withProgress(message = paste("Preparing", def$title), value = 0.5,
                     save_png(tmp, export_fig(def), def$w, def$h, wm_main(), wm_footer()))
        send_file(tmp, sprintf("%s_%s_%s.png", s$gene, s$split$id, id), "image/png")
      }, error = export_failed)
    })
  })
  
  observeEvent(input$dl_all, tryCatch({
    s <- sel(); built <- list(); skipped <- character(); ids <- names(fig_defs)
    file <- tempfile(fileext = ".pdf")
    withProgress(message = "Building figures", value = 0, {
      for (i in seq_along(ids)) {
        def <- fig_defs[[ids[i]]]
        setProgress((i - 1) / length(ids), detail = def$title)
        f <- tryCatch(export_fig(def), error = function(e) e)
        if (inherits(f, "error") || is.null(f)) {
          why <- if (inherits(f, "error") && nzchar(conditionMessage(f))) conditionMessage(f) else "not available"
          skipped <- c(skipped, paste0(def$title, ": ", why))
        } else built[[ids[i]]] <- list(fig = f, w = def$w, h = def$h, title = def$title)
      }
    })
    b <- base()
    cover <- c(paste("Gene:", s$gene),
               paste("Split:", s$split$label),
               paste("Cohort:", cohort_label(rv$active), " | data version", rv$data$build_info$version),
               sprintf("Patients: %d with RNA-seq, %d with survival data", nrow(b$df), sum(b$df$os_ok)),
               paste("Generated:", format(Sys.time(), "%Y-%m-%d %H:%M")))
    save_pdf(file, built, cover, skipped, wm_main(), wm_footer())
    send_file(file, sprintf("%s_%s_figures.pdf", s$gene, s$split$id), "application/pdf")
  }, error = export_failed))
  
  # ---------- diagnostics ----------
  pkg_results <- eventReactive(input$run_pkg, {
    n <- nrow(pkgs_to_check); out <- vector("list", n)
    withProgress(message = "Checking packages", value = 0, {
      for (i in seq_len(n)) {
        setProgress((i - 1) / n, detail = pkgs_to_check$package[i])
        out[[i]] <- check_one_package(pkgs_to_check$package[i])
      }
    })
    res <- do.call(rbind, out); res$needed_for <- pkgs_to_check$needed_for
    res[, c("package", "needed_for", "status", "seconds")]
  })
  output$pkg_table <- renderTable(pkg_results())
  
  speed <- reactiveVal(data.frame(test = character(), result = character(), seconds = numeric(),
                                  stringsAsFactors = FALSE))
  add_speed <- function(test, result, secs) {
    speed(rbind(speed(), data.frame(test = test, result = result, seconds = round(secs, 2),
                                    stringsAsFactors = FALSE)))
  }
  speed_inputs <- function() {
    b <- tryCatch(base(), error = function(e) NULL)
    if (is.null(b)) showNotification("Load data and analyze a gene first.", type = "warning")
    b
  }
  observeEvent(input$run_perm, {
    b <- speed_inputs(); if (is.null(b)) return()
    B <- max(20, as.integer(input$perm_B)); t0 <- Sys.time()
    ok <- b$df$os_ok; splits <- lapply(all_splits(b$df$expr), function(g) g[ok])
    perm <- withProgress(message = "Timing permutations", value = 0,
                         perm_min_p(b$df$time[ok], b$df$event[ok], splits, B, progress = function(f) setProgress(f)))
    secs <- as.numeric(difftime(Sys.time(), t0, units = "secs"))
    add_speed(sprintf("Permutation min-p, %s, B = %d", b$gene, B),
              sprintf("est. %.0f s for B = 2,000", secs * 2000 / B), secs)
  })
  observeEvent(input$run_welch, {
    b <- speed_inputs(); if (is.null(b)) return()
    t0 <- Sys.time()
    res <- de_table(rv$data$expr[, b$keep, drop = FALSE], make_split(b$df$expr, 0.5))
    add_speed(sprintf("Welch t-tests, %d genes", nrow(res)), "completed",
              as.numeric(difftime(Sys.time(), t0, units = "secs")))
  })
  observeEvent(input$run_limma, {
    lim <- "limma"   # kept in a variable so Shinylive doesn't try to bundle it
    if (!requireNamespace(lim, quietly = TRUE)) {
      showNotification("limma is not loaded. Run the package check first.", type = "warning"); return()
    }
    b <- speed_inputs(); if (is.null(b)) return()
    t0 <- Sys.time()
    limma_benchmark(rv$data$expr[, b$keep, drop = FALSE], make_split(b$df$expr, 0.5))
    add_speed(sprintf("limma, %d genes", nrow(rv$data$expr)), "completed",
              as.numeric(difftime(Sys.time(), t0, units = "secs")))
  })
  output$speed_table <- renderTable(speed())
}

shinyApp(ui, server)