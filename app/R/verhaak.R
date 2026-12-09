# ============================================================
# Verhaak subtype: lookups, association test, independence (LRT)
# ============================================================
subtype_names <- c("Classical", "Mesenchymal", "Neural", "Proneural")

# Leave-one-gene-out calls are used when the query gene is in a signature
verhaak_for_gene <- function(d, gene) {
  if (!is.null(d$verhaak_loo) && !is.null(d$verhaak_loo[[gene]])) return(d$verhaak_loo[[gene]])
  d$verhaak
}

verhaak_association <- function(group, subtype) {
  tab <- table(group, droplevels(subtype))
  if (ncol(tab) < 2) return(list(test = "Not testable", p = NA_real_, tab = tab))
  chi <- suppressWarnings(stats::chisq.test(tab))
  if (any(chi$expected < 5)) {
    ft <- stats::fisher.test(tab, simulate.p.value = TRUE, B = 10000)
    list(test = "Fisher's exact test", p = ft$p.value, tab = tab)
  } else {
    list(test = "Chi-squared test", p = chi$p.value, tab = tab)
  }
}

# Does the gene add information beyond subtype + clinical covariates?
verhaak_lrt <- function(df) {
  clin <- covars_present(df, c("age", "sex", "treatment"))
  cc <- stats::na.omit(df[, c("time", "event", "group", "subtype", clin)])
  cc$subtype <- droplevels(cc$subtype)
  base <- fit_cox(cc, paste(c("subtype", clin), collapse = " + "))
  full <- fit_cox(cc, paste(c("group", "subtype", clin), collapse = " + "))
  if (is.null(base) || is.null(full)) return(NULL)
  chisq <- 2 * (full$loglik[2] - base$loglik[2])
  dfree <- length(stats::coef(full)) - length(stats::coef(base))
  list(chisq = chisq, df = dfree, p = stats::pchisq(chisq, dfree, lower.tail = FALSE),
       c_base = unname(summary(base)$concordance[1]),
       c_full = unname(summary(full)$concordance[1]),
       n = full$n, events = full$nevent)
}