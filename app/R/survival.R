# ============================================================
# Cutoffs + survival helpers (Phase 0 subset; Phase 1 extends these)
# ============================================================

# The five splits. One rule for all: High = value > cutoff, Low = value <= cutoff.
split_defs <- data.frame(
  id    = c("Q4_vs_Q1Q3", "Q1_vs_Q2Q4", "Median", "T3_vs_T1T2", "T1_vs_T2T3"),
  label = c("Q4 vs Q1-Q3", "Q1 vs Q2-Q4", "Median", "T3 vs T1-T2", "T1 vs T2-T3"),
  prob  = c(0.75, 0.25, 0.50, 2/3, 1/3),
  stringsAsFactors = FALSE
)

make_split <- function(x, prob) {
  cutoff <- stats::quantile(x, probs = prob, na.rm = TRUE, names = FALSE)
  factor(ifelse(x > cutoff, "High", "Low"), levels = c("Low", "High"))
}

logrank_p <- function(time, event, group) {
  if (length(unique(group)) < 2) return(NA_real_)
  sd <- survival::survdiff(survival::Surv(time, event) ~ group)
  stats::pchisq(sd$chisq, df = 1, lower.tail = FALSE)
}

all_splits <- function(x) lapply(split_defs$prob, function(pr) make_split(x, pr))

# Minimum log-rank p across the five splits
min_split_p <- function(time, event, splits) {
  min(vapply(splits, function(g) logrank_p(time, event, g), numeric(1)), na.rm = TRUE)
}

# Permutation: shuffle (time, event) pairs together; groups stay fixed
perm_min_p <- function(time, event, splits, B, progress = NULL) {
  out <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample.int(length(time))
    out[b] <- min_split_p(time[idx], event[idx], splits)
    if (!is.null(progress) && b %% 10 == 0) progress(b / B)
  }
  out
}

# Vectorized Welch t-test across all genes (base R speed benchmark)
fast_welch <- function(mat, group) {
  a <- mat[, group == "High", drop = FALSE]
  b <- mat[, group == "Low",  drop = FALSE]
  ma <- rowMeans(a); mb <- rowMeans(b)
  va <- rowSums((a - ma)^2) / (ncol(a) - 1)
  vb <- rowSums((b - mb)^2) / (ncol(b) - 1)
  se <- sqrt(va / ncol(a) + vb / ncol(b))
  t  <- (ma - mb) / se
  df <- (va / ncol(a) + vb / ncol(b))^2 /
    ((va / ncol(a))^2 / (ncol(a) - 1) + (vb / ncol(b))^2 / (ncol(b) - 1))
  data.frame(gene = rownames(mat), logFC = ma - mb, t = t,
             p = 2 * stats::pt(-abs(t), df), stringsAsFactors = FALSE)
}