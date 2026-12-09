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
  # optional elements
  if (!is.null(obj$verhaak) && !all(c("patient_id", "subtype") %in% names(obj$verhaak)))
    problems <- c(problems, "verhaak must have patient_id and subtype columns.")
  if (!is.null(obj$gene_sets) && !is.list(obj$gene_sets))
    problems <- c(problems, "gene_sets must be a named list of gene vectors.")
  problems
}

# Synthetic data with the same structure as the real build output, plus
# planted biology so every panel has something to show. Not real patients.
make_demo_data <- function(n_genes = 8000, n_samples = 170, seed = 7) {
  set.seed(seed)
  named <- c("EGFR", "CD44", "OLIG2", "KCNH2", "PDGFRA", "NF1", "CHI3L1", "SOX2", "PTEN", "MKI67")
  genes <- c(named, sprintf("DEMO%05d", seq_len(n_genes - length(named))))
  ids   <- sprintf("DEMO-%04d", seq_len(n_samples))
  pool  <- seq(length(named) + 1, n_genes)
  
  base <- stats::rgamma(n_genes, shape = 2, rate = 0.6)
  sdv  <- stats::runif(n_genes, 0.4, 1.1)
  expr <- matrix(stats::rnorm(n_genes * n_samples), nrow = n_genes) * sdv + base
  
  # a latent programme that EGFR tracks and that drives survival
  driver <- stats::rnorm(n_samples)
  expr[1, ] <- base[1] + 2 + 1.2 * driver + stats::rnorm(n_samples, 0, 0.5)
  up_idx <- sample(pool, 220)
  dn_idx <- sample(setdiff(pool, up_idx), 180)
  expr[up_idx, ] <- expr[up_idx, ] + outer(stats::runif(220, 0.6, 1.6), driver)
  expr[dn_idx, ] <- expr[dn_idx, ] - outer(stats::runif(180, 0.6, 1.4), driver)
  expr <- pmax(expr, 0)
  dimnames(expr) <- list(genes, ids)
  
  # Verhaak-style scores (z-scored) and calls
  sc <- cbind(Classical   =  0.9 * driver + stats::rnorm(n_samples, 0, 0.9),
              Mesenchymal =  0.3 * driver + stats::rnorm(n_samples),
              Neural      =  stats::rnorm(n_samples),
              Proneural   = -0.6 * driver + stats::rnorm(n_samples, 0, 0.9))
  sc <- scale(sc)
  subtype <- factor(colnames(sc)[max.col(sc, ties.method = "first")], levels = colnames(sc))
  verhaak <- data.frame(patient_id = ids, sc, subtype = subtype, stringsAsFactors = FALSE)
  
  tx_levels <- c("Combination Therapy", "Radiotherapy", "Chemotherapy", "None/Unknown")
  treatment <- factor(sample(tx_levels, n_samples, TRUE, prob = c(0.62, 0.14, 0.05, 0.19)),
                      levels = tx_levels)
  age <- round(stats::rnorm(n_samples, 60, 11))
  lp  <- 0.45 * driver + 0.025 * (age - 60) + c(0, 0.5, 0.6, 0.9)[as.integer(treatment)] +
    0.3 * (subtype == "Mesenchymal")
  t_ev <- stats::rexp(n_samples, rate = 0.055 * exp(lp))
  t_cn <- stats::runif(n_samples, 4, 72)
  
  clinical <- data.frame(
    patient_id = ids, age = age,
    sex = factor(sample(c("female", "male"), n_samples, TRUE, prob = c(0.4, 0.6))),
    treatment = treatment, OS = pmin(t_ev, t_cn), event = as.integer(t_ev <= t_cn),
    stringsAsFactors = FALSE
  )
  clinical$os_valid <- clinical$OS > 0
  
  # Hallmark-named gene sets with synthetic members; some enriched on purpose
  plan <- list(
    EPITHELIAL_MESENCHYMAL_TRANSITION = list(up_idx, 0.45), HYPOXIA = list(up_idx, 0.35),
    INFLAMMATORY_RESPONSE = list(up_idx, 0.30), TNFA_SIGNALING_VIA_NFKB = list(up_idx, 0.25),
    ANGIOGENESIS = list(up_idx, 0.20), OXIDATIVE_PHOSPHORYLATION = list(dn_idx, 0.45),
    MYC_TARGETS_V1 = list(dn_idx, 0.35), E2F_TARGETS = list(dn_idx, 0.20),
    G2M_CHECKPOINT = list(NULL, 0), DNA_REPAIR = list(NULL, 0), APOPTOSIS = list(NULL, 0),
    P53_PATHWAY = list(NULL, 0), KRAS_SIGNALING_UP = list(NULL, 0),
    INTERFERON_GAMMA_RESPONSE = list(NULL, 0), GLYCOLYSIS = list(NULL, 0),
    FATTY_ACID_METABOLISM = list(NULL, 0), UNFOLDED_PROTEIN_RESPONSE = list(NULL, 0),
    IL6_JAK_STAT3_SIGNALING = list(NULL, 0)
  )
  gene_sets <- lapply(plan, function(p) {
    size <- sample(60:180, 1); k <- round(size * p[[2]])
    idx <- c(if (k) sample(p[[1]], k), sample(setdiff(pool, p[[1]]), size - k))
    genes[idx]
  })
  names(gene_sets) <- paste0("HALLMARK_", names(plan))
  
  list(expr = expr, clinical = clinical, verhaak = verhaak, gene_sets = gene_sets,
       build_info = list(version = "Demo (synthetic data)", built_at = Sys.time()))
}