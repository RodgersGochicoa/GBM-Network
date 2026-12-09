# ============================================================
# Differential expression + preranked GSEA (base R; browser-safe)
# limma / fgsea can replace these later without changing the screens.
# ============================================================

# Vectorised Welch t-test, every gene at once. logFC = mean(High) - mean(Low)
# on log2(TPM+1), i.e. a log2 fold change.
fast_welch <- function(mat, group) {
  a <- mat[, group == "High", drop = FALSE]
  b <- mat[, group == "Low",  drop = FALSE]
  na <- ncol(a); nb <- ncol(b)
  ma <- rowMeans(a); mb <- rowMeans(b)
  va <- rowSums((a - ma)^2) / (na - 1)
  vb <- rowSums((b - mb)^2) / (nb - 1)
  se <- sqrt(va / na + vb / nb)
  t  <- (ma - mb) / se
  df <- (va / na + vb / nb)^2 / ((va / na)^2 / (na - 1) + (vb / nb)^2 / (nb - 1))
  data.frame(gene = rownames(mat), logFC = ma - mb, t = t,
             p = 2 * stats::pt(-abs(t), df), stringsAsFactors = FALSE)
}

de_table <- function(mat, group) {
  res <- fast_welch(mat, group)
  res$FDR <- stats::p.adjust(res$p, method = "BH")
  res
}

classify_de <- function(res, fdr = 0.05, lfc = 1) {
  ok <- !is.na(res$FDR)
  factor(ifelse(ok & res$FDR < fdr & res$logFC >  lfc, "Up",
                ifelse(ok & res$FDR < fdr & res$logFC < -lfc, "Down", "NS")),
         levels = c("Up", "Down", "NS"))
}

# Enrichment score from hit positions only (O(set size)).
# pos: sorted ranks of set members; w: |stat| at those ranks; N: genes ranked.
gsea_es <- function(pos, w, N) {
  k <- length(pos)
  if (k == 0 || k >= N) return(0)
  hit  <- cumsum(w) / sum(w)
  miss <- (pos - seq_len(k)) / (N - k)
  top    <- max(hit - miss)
  bottom <- min(0, c(0, hit)[seq_len(k)] - miss)
  if (top > -bottom) top else bottom
}

# Preranked GSEA with gene-set permutation
run_gsea <- function(stats, gene_sets, B = 500, min_size = 15, max_size = 500, progress = NULL) {
  ranked <- sort(stats, decreasing = TRUE)
  N <- length(ranked); w_all <- abs(ranked); nm <- names(ranked)
  sets <- names(gene_sets)
  rows <- vector("list", length(sets))
  for (s in seq_along(sets)) {
    pos <- sort(match(intersect(gene_sets[[s]], nm), nm))
    k <- length(pos)
    if (k >= min_size && k <= max_size) {
      es <- gsea_es(pos, w_all[pos], N)
      null <- vapply(seq_len(B), function(b) {
        pp <- sort(sample.int(N, k)); gsea_es(pp, w_all[pp], N)
      }, numeric(1))
      if (es >= 0) {
        ref <- null[null >= 0]
        nes <- if (length(ref)) es / mean(ref) else NA_real_
        p   <- (1 + sum(ref >= es)) / (1 + length(ref))
      } else {
        ref <- null[null < 0]
        nes <- if (length(ref)) es / abs(mean(ref)) else NA_real_
        p   <- (1 + sum(ref <= es)) / (1 + length(ref))
      }
      rows[[s]] <- data.frame(pathway = sets[s], size = k, ES = es, NES = nes, p = p,
                              stringsAsFactors = FALSE)
    }
    if (!is.null(progress)) progress(s / length(sets))
  }
  out <- do.call(rbind, rows)
  if (is.null(out)) return(NULL)
  out$FDR <- stats::p.adjust(out$p, method = "BH")
  out[order(-abs(out$NES)), ]
}

# Full running-score curve for one pathway (for the enrichment plot)
gsea_curve <- function(ranked, set) {
  N <- length(ranked); hits <- names(ranked) %in% set; k <- sum(hits)
  w <- ifelse(hits, abs(ranked), 0)
  step <- ifelse(hits, w / sum(w), -1 / (N - k))
  data.frame(rank = seq_len(N), rs = cumsum(step), hit = hits)
}

# "HALLMARK_TNFA_SIGNALING_VIA_NFKB" -> "TNFA signaling via NFKB"
pretty_pathway <- function(x) {
  keep_upper <- c("MYC", "E2F", "G2M", "DNA", "TNFA", "NFKB", "IL6", "JAK", "STAT3", "STAT5",
                  "IL2", "KRAS", "P53", "UV", "TGF", "PI3K", "AKT", "MTOR", "WNT", "MTORC1",
                  "UPR", "ROS")
  vapply(x, function(s) {
    words <- strsplit(sub("^HALLMARK_", "", s), "_")[[1]]
    words <- ifelse(toupper(words) %in% keep_upper, toupper(words),
                    ifelse(toupper(words) == "UP", "up", ifelse(toupper(words) == "DN", "down", tolower(words))))
    out <- paste(words, collapse = " ")
    if (!toupper(words[1]) %in% keep_upper) out <- paste0(toupper(substr(out, 1, 1)), substring(out, 2))
    out
  }, character(1), USE.NAMES = FALSE)
}