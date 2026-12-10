# ============================================================
# Survival: the five splits, log-rank, permutation min-p, Cox models
# ============================================================

# One rule for all splits (as in the lab pipeline): High = value >= cutoff, Low = value < cutoff.
# Cutoffs are computed on every patient with RNA-seq, including those without survival data.
split_defs <- data.frame(
  id    = c("Q4_vs_Q1Q3", "Q1_vs_Q2Q4", "Median", "T3_vs_T1T2", "T1_vs_T2T3"),
  label = c("Q4 vs Q1-Q3", "Q1 vs Q2-Q4", "Median", "T3 vs T1-T2", "T1 vs T2-T3"),
  prob  = c(0.75, 0.25, 0.50, 2/3, 1/3),
  stringsAsFactors = FALSE
)

make_split <- function(x, prob) {
  cutoff <- stats::quantile(x, probs = prob, na.rm = TRUE, names = FALSE)
  factor(ifelse(x >= cutoff, "High", "Low"), levels = c("Low", "High"))
}

# Two-group log-rank test (same statistic as survival::survdiff), vectorised
# so permutations stay fast in the browser.
fast_logrank_p <- function(time, event, high) {
  ok <- !is.na(time) & !is.na(event) & !is.na(high)
  time <- time[ok]; event <- event[ok]; high <- high[ok]
  if (!any(high) || all(high)) return(NA_real_)
  ev_t <- time[event == 1]
  if (!length(ev_t)) return(NA_real_)
  ut     <- sort(unique(ev_t))
  ts_all <- sort(time)
  ts_hi  <- sort(time[high])
  n_risk <- length(ts_all) - findInterval(ut, ts_all, left.open = TRUE)
  n1     <- length(ts_hi)  - findInterval(ut, ts_hi,  left.open = TRUE)
  idx <- match(ev_t, ut)
  d   <- tabulate(idx, nbins = length(ut))
  d1  <- tabulate(idx[high[event == 1]], nbins = length(ut))
  e1  <- d * n1 / n_risk
  v   <- ifelse(n_risk > 1,
                d * (n1 / n_risk) * (1 - n1 / n_risk) * (n_risk - d) / (n_risk - 1), 0)
  V <- sum(v)
  if (V <= 0) return(NA_real_)
  stats::pchisq((sum(d1) - sum(e1))^2 / V, df = 1, lower.tail = FALSE)
}

logrank_p <- function(time, event, group) fast_logrank_p(time, event, group == "High")

all_splits <- function(x) lapply(split_defs$prob, function(pr) make_split(x, pr))

min_split_p <- function(time, event, splits) {
  min(vapply(splits, function(g) logrank_p(time, event, g), numeric(1)), na.rm = TRUE)
}

# Shuffle (time, event) pairs together; groups stay fixed.
perm_min_p <- function(time, event, splits, B, progress = NULL) {
  out <- numeric(B)
  for (b in seq_len(B)) {
    idx <- sample.int(length(time))
    out[b] <- min_split_p(time[idx], event[idx], splits)
    if (!is.null(progress) && b %% 25 == 0) progress(b / B)
  }
  out
}

# Single-step min-p adjustment: each split's p against the null minimum p
perm_adjust <- function(p_obs, perm) {
  vapply(p_obs, function(p) if (is.na(p)) NA_real_ else (1 + sum(perm <= p)) / (length(perm) + 1),
         numeric(1))
}

# ---------------- Cox ----------------
fit_cox <- function(df, rhs) {
  f <- stats::as.formula(paste("Surv(time, event) ~", rhs))
  withCallingHandlers(
    tryCatch(survival::coxph(f, data = df), error = function(e) NULL),
    warning = function(w) invokeRestart("muffleWarning")
  )
}

empty_term <- data.frame(HR = NA_real_, lower = NA_real_, upper = NA_real_, p = NA_real_,
                         n = NA_integer_, events = NA_integer_, ph_p = NA_real_)

cox_term <- function(fit, pattern, ph = TRUE) {
  if (is.null(fit)) return(empty_term)
  s  <- summary(fit)
  co <- s$coefficients; ci <- s$conf.int
  i  <- grep(pattern, rownames(co))[1]
  if (is.na(i)) return(empty_term)
  ph_p <- NA_real_
  if (ph) {
    z <- tryCatch(survival::cox.zph(fit)$table, error = function(e) NULL)
    if (!is.null(z)) ph_p <- z[nrow(z), "p"]          # GLOBAL row
  }
  data.frame(HR = ci[i, "exp(coef)"], lower = ci[i, "lower .95"], upper = ci[i, "upper .95"],
             p = co[i, "Pr(>|z|)"], n = fit$n, events = fit$nevent, ph_p = ph_p)
}

# Clinical covariates used in adjusted models, when present with 2+ levels.
# grade is only in files whose clinical data record it (typically LGG).
CLIN_VARS <- c("age", "sex", "treatment", "grade")

clin_label <- function(clin) {
  nm <- c(age = "age", sex = "sex", treatment = "treatment", grade = "grade")[clin]
  out <- paste(nm, collapse = " + ")
  paste0(toupper(substr(out, 1, 1)), substring(out, 2))
}

covars_present <- function(df, vars) {
  vars[vapply(vars, function(v) v %in% names(df) && length(unique(stats::na.omit(df[[v]]))) > 1,
              logical(1))]
}

# The six (or four, without subtype) models for the selected split
cox_models <- function(df) {
  clin <- covars_present(df, CLIN_VARS)
  sub  <- covars_present(df, "subtype")
  adj  <- clin_label(clin)
  specs <- list(
    c("Binary",     "Unadjusted", "group",                                   "^groupHigh$"),
    c("Binary",     adj,          paste(c("group", clin), collapse = " + "), "^groupHigh$"),
    c("Continuous", "Unadjusted", "expr",                                    "^expr$"),
    c("Continuous", adj,          paste(c("expr", clin), collapse = " + "),  "^expr$")
  )
  if (length(sub)) {
    specs <- append(specs, list(
      c("Binary", "+ Verhaak subtype", paste(c("group", clin, sub), collapse = " + "), "^groupHigh$")), 2)
    specs <- append(specs, list(
      c("Continuous", "+ Verhaak subtype", paste(c("expr", clin, sub), collapse = " + "), "^expr$")))
  }
  rows <- lapply(specs, function(s) cbind(variable = s[1], model = s[2], cox_term(fit_cox(df, s[3]), s[4])))
  do.call(rbind, rows)
}

# All terms of a fitted model, labelled for the forest plot
tidy_cox <- function(fit, gene) {
  s <- summary(fit); co <- s$coefficients; ci <- s$conf.int
  terms <- rownames(co); lab <- terms
  ref_sex <- if (!is.null(fit$xlevels$sex)) fit$xlevels$sex[1] else ""
  lab[terms == "groupHigh"] <- paste0(gene, ": high vs low")
  lab[terms == "expr"]      <- paste0(gene, " (per log2 unit)")
  lab[terms == "age"]       <- "Age (per year)"
  is_sex <- grepl("^sex", terms)
  lab[is_sex] <- paste0("Sex: ", sub("^sex", "", terms[is_sex]), " vs ", ref_sex)
  is_tx <- grepl("^treatment", terms)
  lab[is_tx] <- paste0("Treatment: ", sub("^treatment", "", terms[is_tx]))
  is_gr <- grepl("^grade", terms)
  ref_gr <- if (!is.null(fit$xlevels$grade)) fit$xlevels$grade[1] else ""
  lab[is_gr] <- paste0("Grade: ", sub("^grade", "", terms[is_gr]), " vs ", ref_gr)
  is_sub <- grepl("^subtype", terms)
  lab[is_sub] <- paste0("Subtype: ", sub("^subtype", "", terms[is_sub]))
  data.frame(term = terms, label = lab, HR = ci[, "exp(coef)"], lower = ci[, "lower .95"],
             upper = ci[, "upper .95"], p = co[, "Pr(>|z|)"],
             is_gene = terms %in% c("groupHigh", "expr"), stringsAsFactors = FALSE)
}

# Cutoff scan: log-rank, unadjusted HR and Holm p for each split
scan_splits <- function(df) {
  rows <- lapply(seq_len(nrow(split_defs)), function(i) {
    g  <- make_split(df$expr, split_defs$prob[i])
    n  <- table(g)
    hr <- if (length(unique(g)) == 2)
      cox_term(fit_cox(data.frame(time = df$time, event = df$event, group = g), "group"),
               "^groupHigh$", ph = FALSE) else empty_term
    data.frame(id = split_defs$id[i], label = split_defs$label[i],
               cutoff = stats::quantile(df$expr, split_defs$prob[i], names = FALSE),
               n_low = n[["Low"]], n_high = n[["High"]],
               HR = hr$HR, lower = hr$lower, upper = hr$upper,
               p_logrank = logrank_p(df$time, df$event, g), stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  out$p_holm <- stats::p.adjust(out$p_logrank, method = "holm")
  out
}