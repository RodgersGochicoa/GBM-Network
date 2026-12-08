# ============================================================
# Load + validate the processed object; synthetic demo data
# ============================================================

validate_processed <- function(obj) {
  problems <- character()
  if (!is.list(obj)) return("File is not an R list (expected the processed .rds).")
  for (nm in c("expr", "clinical", "build_info"))
    if (is.null(obj[[nm]])) problems <- c(problems, paste0("Missing element: ", nm))
  if (length(problems)) return(problems)
  
  if (!is.matrix(obj$expr) || !is.numeric(obj$expr))
    problems <- c(problems, "expr is not a numeric matrix.")
  need <- c("patient_id", "OS", "event", "os_valid", "age", "sex", "treatment")
  miss <- setdiff(need, names(obj$clinical))
  if (length(miss)) problems <- c(problems, paste0("clinical is missing: ", paste(miss, collapse = ", ")))
  if (!length(problems) && !identical(as.character(obj$clinical$patient_id), colnames(obj$expr)))
    problems <- c(problems, "clinical$patient_id does not match the expression matrix columns.")
  problems
}

# Synthetic data with the same structure as the real build output.
# Not real patients: for testing the site before/without the drive.
make_demo_data <- function(n_genes = 19000, n_samples = 170, seed = 1) {
  set.seed(seed)
  genes <- c("KCNH2", "CD44", "EGFR", "OLIG2", sprintf("DEMO%05d", seq_len(n_genes - 4)))
  ids   <- sprintf("DEMO-%04d", seq_len(n_samples))
  base  <- stats::rgamma(n_genes, shape = 2, rate = 0.6)
  expr  <- matrix(pmax(0, stats::rnorm(n_genes * n_samples, mean = base, sd = 0.8)),
                  nrow = n_genes, dimnames = list(genes, ids))
  
  # Make KCNH2 mildly prognostic so the KM curve shows something
  risk <- scale(expr["KCNH2", ])[, 1]
  t_ev <- stats::rexp(n_samples, rate = 0.06 * exp(0.4 * risk))
  t_cn <- stats::runif(n_samples, 6, 60)
  clinical <- data.frame(
    patient_id = ids,
    age        = round(stats::rnorm(n_samples, 60, 12)),
    sex        = factor(sample(c("female", "male"), n_samples, TRUE, prob = c(0.4, 0.6))),
    treatment  = factor(sample(c("Combination Therapy", "Radiotherapy", "Chemotherapy", "None/Unknown"),
                               n_samples, TRUE, prob = c(0.6, 0.15, 0.05, 0.2)),
                        levels = c("Combination Therapy", "Radiotherapy", "Chemotherapy", "None/Unknown")),
    OS         = pmin(t_ev, t_cn),
    event      = as.integer(t_ev <= t_cn),
    stringsAsFactors = FALSE
  )
  clinical$os_valid <- clinical$OS > 0
  list(expr = expr, clinical = clinical,
       build_info = list(version = "DEMO (synthetic data)", built_at = Sys.time()))
}