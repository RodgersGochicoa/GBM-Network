# ============================================================
# Package availability check (Phase 0)
# Package names are kept in a character vector on purpose: Shinylive bundles
# packages it finds in library()/pkg:: calls, and an unavailable package there
# could break the whole export. Here we test them at runtime instead.
# ============================================================

pkgs_to_check <- data.frame(
  package = c("survival", "ggplot2", "dplyr", "tidyr", "broom",
              "survminer", "ggpubr", "ggrepel", "cowplot", "patchwork",
              "limma", "edgeR", "fgsea", "GSVA", "msigdbr", "data.table"),
  needed_for = c("KM, Cox", "all plots", "data handling", "data handling", "Cox tables",
                 "KM risk tables (optional)", "violin stats (optional)", "volcano labels",
                 "figure layout", "GSEA panel layout",
                 "differential expression", "miRNA voom (with limma)", "GSEA", "ssGSEA (precomputed instead)",
                 "gene sets (precomputed instead)", "fast tables (optional)"),
  stringsAsFactors = FALSE
)

wasm_repos <- c("https://repo.r-wasm.org",
                "https://bioc.r-universe.dev",
                "https://cran.r-universe.dev")

in_browser <- function() identical(R.version$os, "emscripten")

check_one_package <- function(p) {
  t0 <- Sys.time()
  if (requireNamespace(p, quietly = TRUE)) {
    status <- "Available (bundled)"
  } else if (in_browser()) {
    webr_install <- getExportedValue("webr", "install")
    res <- tryCatch({ webr_install(p, repos = wasm_repos); "ok" },
                    error = function(e) conditionMessage(e))
    status <- if (requireNamespace(p, quietly = TRUE)) "Available (installed at runtime)" else
      paste0("NOT available", if (!identical(res, "ok")) paste0(": ", res) else "")
  } else {
    status <- "Not installed (running in desktop R)"
  }
  data.frame(package = p, status = status,
             seconds = round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1),
             stringsAsFactors = FALSE)
}

# Optional limma speed test (looked up at runtime, so the export never requires it)
limma_benchmark <- function(mat, group) {
  lmFit   <- getExportedValue("limma", "lmFit")
  eBayes  <- getExportedValue("limma", "eBayes")
  design  <- stats::model.matrix(~ group)
  fit     <- eBayes(lmFit(mat, design), trend = TRUE, robust = TRUE)
  invisible(fit)
}