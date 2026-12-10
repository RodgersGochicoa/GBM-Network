# ============================================================
# Methylation + miRNA: validation, sample balance, analyses.
# Groups always come from the RNA split (all RNA patients) and are then
# subset to the patients who have the other data type.
# ============================================================
METH_FDR <- 0.05; METH_DB <- 0.05      # gene-level promoter: FDR and |delta beta|
MIR_FDR  <- 0.05; MIR_LFC <- 1
MDG_R    <- -0.40; MDG_COR_FDR <- 0.10 # inverse methylation-expression correlation

OMICS_BLOCK_N      <- 3    # below this in either group: no analysis
OMICS_CAUTION_N    <- 10   # caution if the smaller group is under this...
OMICS_CAUTION_FRAC <- 0.15 # ...or under this fraction of patients

validate_omics <- function(obj) {
  mod <- obj$build_info$modality
  if (identical(mod, "methylation")) {
    if (!is.matrix(obj$meth_gene)) return("Methylation file has no meth_gene matrix.")
  } else if (identical(mod, "mirna")) {
    if (!is.matrix(obj$counts)) return("miRNA file has no counts matrix.")
  } else return("Unknown data type in file.")
  character()
}

balance_info <- function(group, label) {
  n <- table(factor(group, levels = c("Low", "High"))); tot <- sum(n); small <- min(n)
  level <- if (small < OMICS_BLOCK_N) "blocked" else
    if (small < OMICS_CAUTION_N || small / max(tot, 1) < OMICS_CAUTION_FRAC) "caution" else "ok"
  msg <- switch(level,
                blocked = sprintf("Only %d Low and %d High patients have %s data for this split. That is too few to compare; choose another split.",
                                  n[["Low"]], n[["High"]], label),
                caution = sprintf("Unbalanced groups: %d Low vs %d High patients have %s data. Results for this split are unstable; interpret with caution.",
                                  n[["Low"]], n[["High"]], label),
                ok = "")
  list(level = level, n_low = n[["Low"]], n_high = n[["High"]], total = tot, msg = msg)
}
n_label <- function(b) sprintf("n = %d low, %d high", b$n_low, b$n_high)

have_pkg <- function(p) requireNamespace(p, quietly = TRUE)

# Welch t-test per row, tolerating missing values
welch_na <- function(X, g) {
  A <- X[, g == "High", drop = FALSE]; B <- X[, g == "Low", drop = FALSE]
  na <- rowSums(!is.na(A)); nb <- rowSums(!is.na(B))
  ma <- rowMeans(A, na.rm = TRUE); mb <- rowMeans(B, na.rm = TRUE)
  va <- rowSums((A - ma)^2, na.rm = TRUE) / (na - 1)
  vb <- rowSums((B - mb)^2, na.rm = TRUE) / (nb - 1)
  se <- sqrt(va / na + vb / nb); t <- (ma - mb) / se
  df <- (va / na + vb / nb)^2 / ((va / na)^2 / (na - 1) + (vb / nb)^2 / (nb - 1))
  p <- 2 * stats::pt(-abs(t), df); p[na < 2 | nb < 2 | !is.finite(p)] <- NA
  data.frame(feature = rownames(X), diff = ma - mb, t = t, p = p, stringsAsFactors = FALSE)
}

# Row-wise Pearson correlation between two same-shaped matrices (pairwise complete)
rowcor_na <- function(X, Y) {
  ok <- !is.na(X) & !is.na(Y); n <- rowSums(ok)
  X[!ok] <- NA; Y[!ok] <- NA
  xc <- X - rowMeans(X, na.rm = TRUE); yc <- Y - rowMeans(Y, na.rm = TRUE)
  xc[!ok] <- 0; yc[!ok] <- 0
  r <- rowSums(xc * yc) / sqrt(rowSums(xc^2) * rowSums(yc^2))
  tt <- r * sqrt((n - 2) / pmax(1 - r^2, 1e-12))
  p <- 2 * stats::pt(-abs(tt), pmax(n - 2, 1)); p[n < 10 | !is.finite(r)] <- NA
  data.frame(gene = rownames(X), r = r, p = p, n = n, stringsAsFactors = FALSE)
}

beta_to_m <- function(b) { b <- pmin(pmax(b, 1e-4), 1 - 1e-4); log2(b / (1 - b)) }

# ---------------- methylation ----------------
# Tested on M-values (Welch); effect size reported as delta beta (High - Low)
meth_de <- function(B, g) {
  w  <- welch_na(beta_to_m(B), g)
  db <- rowMeans(B[, g == "High", drop = FALSE], na.rm = TRUE) -
    rowMeans(B[, g == "Low",  drop = FALSE], na.rm = TRUE)
  data.frame(gene = w$feature, delta_beta = db, t = w$t, p = w$p,
             FDR = stats::p.adjust(w$p, "BH"), stringsAsFactors = FALSE)
}

classify_meth <- function(res, fdr = METH_FDR, db = METH_DB) {
  ok <- !is.na(res$FDR) & res$FDR < fdr
  factor(ifelse(ok & res$delta_beta >= db, "Hyper",
                ifelse(ok & res$delta_beta <= -db, "Hypo", "NS")), levels = c("Hyper", "Hypo", "NS"))
}

# Methylation-driven candidates: differentially methylated, inversely correlated
# with the gene's own expression, and moving in the opposite direction to its RNA change
meth_driven <- function(res, cor, rna_de) {
  x <- merge(res, cor, by = "gene")
  x <- merge(x, rna_de[, c("gene", "logFC", "FDR")], by = "gene", suffixes = c("", "_rna"))
  x$cor_FDR <- stats::p.adjust(x$p.y, "BH")
  x <- x[!is.na(x$FDR) & x$FDR < METH_FDR & abs(x$delta_beta) >= METH_DB &
           !is.na(x$r) & x$r < MDG_R & x$cor_FDR < MDG_COR_FDR &
           sign(x$delta_beta) * sign(x$logFC) < 0, ]
  x$mechanism <- ifelse(x$delta_beta > 0, "Hypermethylated, lower expression", "Hypomethylated, higher expression")
  x[order(x$FDR), ]
}

# ---------------- miRNA ----------------
mirna_logcpm <- function(counts) {
  lib <- colSums(counts)
  log2(t(t(counts + 0.5) / (lib + 1)) * 1e6)
}

mirna_filter <- function(counts) {
  cpm <- t(t(counts) / colSums(counts)) * 1e6
  counts[rowSums(cpm >= 1) >= max(3, ceiling(0.1 * ncol(counts))), , drop = FALSE]
}

# limma-voom when limma and edgeR are available in this session; otherwise Welch on log-CPM
mirna_de <- function(counts, g) {
  if (have_pkg("limma") && have_pkg("edgeR")) {
    ex <- function(pkg, fn) getExportedValue(pkg, fn)
    design <- stats::model.matrix(~ g)
    y  <- ex("edgeR", "calcNormFactors")(ex("edgeR", "DGEList")(counts))
    v  <- ex("limma", "voom")(y, design)
    fit <- ex("limma", "eBayes")(ex("limma", "lmFit")(v, design))
    tt <- ex("limma", "topTable")(fit, coef = 2, number = Inf, sort.by = "none")
    return(list(res = data.frame(mirna = rownames(counts), logFC = tt$logFC, t = tt$t, p = tt$P.Value,
                                 FDR = tt$adj.P.Val, stringsAsFactors = FALSE),
                method = "limma-voom (TMM)"))
  }
  w <- welch_na(mirna_logcpm(counts), g)
  list(res = data.frame(mirna = w$feature, logFC = w$diff, t = w$t, p = w$p,
                        FDR = stats::p.adjust(w$p, "BH"), stringsAsFactors = FALSE),
       method = "Welch t-test on log-CPM")
}

classify_mirna <- function(res, fdr = MIR_FDR, lfc = MIR_LFC) {
  ok <- !is.na(res$FDR) & res$FDR < fdr
  factor(ifelse(ok & res$logFC > lfc, "Up", ifelse(ok & res$logFC < -lfc, "Down", "NS")),
         levels = c("Up", "Down", "NS"))
}

# Spearman correlation of every miRNA with the query gene's mRNA
mirna_gene_cor <- function(logcpm, expr) {
  r <- as.numeric(stats::cor(t(logcpm), expr, method = "spearman"))
  n <- length(expr)
  tt <- r * sqrt((n - 2) / pmax(1 - r^2, 1e-12))
  p <- 2 * stats::pt(-abs(tt), n - 2)
  data.frame(mirna = rownames(logcpm), rho = r, p = p, FDR = stats::p.adjust(p, "BH"),
             stringsAsFactors = FALSE)
}