# ============================================================
# BUILD: TCGA RNA-seq processed object (currently TCGA-GBM only)
# Run from the project root whenever raw data change:
#   Rscript data-raw/build_processed_data.R GBM
# (or in RStudio: source("data-raw/build_processed_data.R"))
# The cohort argument is kept so TCGA-LGG can be enabled later.
# Output (on the drive): processed/tcga_<cohort>_rna_v<timestamp>.rds
#                        processed/tcga_<cohort>_rna_v<timestamp>_build_log.txt
# Also stored: Hallmark gene sets, and for GBM the Verhaak ssGSEA subtype calls
# (overall plus leave-one-gene-out versions for genes in the signatures).
# The object stores RAW log2(TPM+1) only. No z-scoring and no scaling
# parameters are saved (cross-cohort z-scoring is done in memory later).
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(jsonlite); library(purrr)
  library(stringr);    library(tibble)
})
source("R/paths.R")

args <- commandArgs(trailingOnly = TRUE)
if (!exists("cohort")) cohort <- if (length(args)) args[1] else Sys.getenv("COHORT", "GBM")
cohort <- toupper(cohort)
ENABLED_COHORTS <- c("GBM")   # add "LGG" once its grade/subgroup handling is written
if (!cohort %in% ENABLED_COHORTS)
  stop("Cohort '", cohort, "' is not enabled yet. Enabled: ", paste(ENABLED_COHORTS, collapse = ", "))

cfg     <- load_config()
rna_dir <- gbm_path(cfg, "data", paste0("TCGA_", cohort), "RNA")
if (!dir.exists(rna_dir)) stop("RNA folder not found: ", rna_dir)

build_log <- character()
log_step <- function(...) {
  msg <- paste0(...)
  message(msg)
  build_log <<- c(build_log, msg)
}
log_step("Build started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
log_step("Cohort: TCGA-", cohort)
log_step("Data root: ", cfg$data_root_resolved)

# ------------------------------------------------------------
# 1. Metadata JSON  (file named metadata.cart, possibly with an extension)
# ------------------------------------------------------------
meta_file <- list.files(rna_dir, pattern = "^metadata\\.cart", full.names = TRUE)
if (length(meta_file) != 1) stop("Expected exactly one metadata.cart file in ", rna_dir,
                                 ", found ", length(meta_file))

strip_star_name <- function(x) {
  x %>% str_remove("\\.tsv$") %>% str_remove("\\.rna_seq\\.augmented_star_gene_counts$")
}

meta <- jsonlite::fromJSON(meta_file) %>%
  as_tibble() %>%
  mutate(
    aliquot_barcode = map_chr(associated_entities, ~ .x$entity_submitter_id[1]),
    case_id         = map_chr(associated_entities, ~ .x$case_id[1]),
    file_key        = strip_star_name(file_name)
  ) %>%
  dplyr::select(file_key, case_id, aliquot_barcode)

# TCGA barcode: TCGA-TSS-PATIENT-SAMPLE(+vial)-PORTION-PLATE-CENTER
parts <- str_split_fixed(meta$aliquot_barcode, "-", 7)
meta$patient_id  <- paste(parts[, 1], parts[, 2], parts[, 3], sep = "-")
meta$sample_type <- substr(parts[, 4], 1, 2)   # 01 = primary solid tumor, 02 = recurrent
log_step("Metadata entries: ", nrow(meta))
log_step("Sample types in metadata: ",
         paste(names(table(meta$sample_type)), table(meta$sample_type), sep = "=", collapse = ", "))

# ------------------------------------------------------------
# 2. Files on disk
# ------------------------------------------------------------
files <- list.files(file.path(rna_dir, "all_samples"), full.names = TRUE)
file_index <- tibble(path = files, file_key = strip_star_name(basename(files)))
log_step("Files in all_samples: ", nrow(file_index))

samples <- meta %>% inner_join(file_index, by = "file_key")
log_step("Metadata entries matched to a file on disk: ", nrow(samples))

# ------------------------------------------------------------
# 3. Clinical (clinical.tsv: one row per treatment/diagnosis per case)
# ------------------------------------------------------------
clin_raw <- data.table::fread(
  file.path(rna_dir, "clinical", "clinical.tsv"),
  na.strings = c("'--", "--", "", "NA"), data.table = FALSE
)
need_cols <- c("cases.case_id", "diagnoses.classification_of_tumor",
               "treatments.treatment_type", "demographic.vital_status",
               "demographic.days_to_death", "diagnoses.days_to_last_follow_up",
               "demographic.gender", "demographic.age_at_index")
missing_cols <- setdiff(need_cols, names(clin_raw))
if (length(missing_cols)) stop("clinical.tsv is missing columns: ", paste(missing_cols, collapse = ", "))
if (!"diagnoses.tumor_grade" %in% names(clin_raw)) clin_raw$diagnoses.tumor_grade <- NA_character_

# Treatment audit: so you can verify what "treated" means in this file
if ("treatments.treatment_or_therapy" %in% names(clin_raw)) {
  log_step("Treatment audit (treatment_or_therapy by treatment_type):")
  log_step(paste(capture.output(print(table(clin_raw$treatments.treatment_type,
                                            clin_raw$treatments.treatment_or_therapy,
                                            useNA = "ifany"))), collapse = "\n"))
}

radiation_types <- c("Brachytherapy, NOS", "Radiation Therapy, NOS", "Radiation, Cyberknife",
                     "Radiation, External Beam", "Radiation, Intensity-Modulated Radiotherapy",
                     "Radiation, Radioisotope", "Radiation, Stereotactic/Gamma Knife/SRS")

first_non_na <- function(x) x[!is.na(x)][1]
max_or_na    <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)

clin_case <- clin_raw %>%
  mutate(
    days_to_death     = suppressWarnings(as.numeric(demographic.days_to_death)),
    days_to_follow_up = suppressWarnings(as.numeric(diagnoses.days_to_last_follow_up))
  ) %>%
  group_by(case_id = cases.case_id) %>%
  summarise(
    has_radio       = any(treatments.treatment_type %in% radiation_types),
    has_chemo       = any(treatments.treatment_type == "Chemotherapy", na.rm = TRUE),
    class_primary   = any(diagnoses.classification_of_tumor == "primary", na.rm = TRUE),
    vital_status    = first_non_na(tolower(demographic.vital_status)),
    days_to_death   = first_non_na(days_to_death),
    days_follow_up  = max_or_na(days_to_follow_up),   # multiple diagnosis rows: take the latest
    sex             = first_non_na(tolower(demographic.gender)),
    age             = first_non_na(suppressWarnings(as.numeric(demographic.age_at_index))),
    grade_raw       = first_non_na(diagnoses.tumor_grade),
    .groups = "drop"
  ) %>%
  mutate(
    treatment = case_when(
      has_radio & has_chemo  ~ "Combination Therapy",
      has_radio & !has_chemo ~ "Radiotherapy",
      !has_radio & has_chemo ~ "Chemotherapy",
      TRUE                   ~ "None/Unknown"
    ),
    event = case_when(
      vital_status == "dead"  ~ 1L,
      vital_status == "alive" ~ 0L,
      TRUE                    ~ NA_integer_      # unknown / not reported -> NA (not assumed alive)
    ),
    OS_days = case_when(event == 1L ~ days_to_death,
                        event == 0L ~ days_follow_up,
                        TRUE        ~ NA_real_),
    OS = OS_days / 30.44,                         # months
    grade = ifelse(grepl("^G[1-4]$", grade_raw), grade_raw, NA_character_)
  )

# ------------------------------------------------------------
# 4. Sample selection: primary -> dedupe (deterministic)
# ------------------------------------------------------------
sel <- samples %>% left_join(clin_case, by = "case_id")
log_step("Samples with a clinical record: ", sum(!is.na(sel$class_primary)),
         " of ", nrow(sel))

log_step("Sample type 01 but NOT classified primary in clinical: ",
         sum(sel$sample_type == "01" & !sel$class_primary %in% TRUE))
log_step("Classified primary in clinical but sample type is NOT 01: ",
         sum(sel$sample_type != "01" & sel$class_primary %in% TRUE))

sel <- sel %>% filter(sample_type == "01", class_primary %in% TRUE)
log_step("After primary filter (sample type 01 AND classified primary): ", nrow(sel))

n_before <- nrow(sel)
sel <- sel %>% arrange(patient_id, aliquot_barcode) %>% distinct(patient_id, .keep_all = TRUE)
log_step("After one-sample-per-patient dedupe: ", nrow(sel),
         " (removed ", n_before - nrow(sel), ")")

# ------------------------------------------------------------
# 5-6. Read expression with gene filters from the STAR files' own
#      GENCODE annotation (no org.Hs.eg.db needed):
#   - gene_type == "protein_coding"
#   - drop *_PAR_Y rows (all-zero duplicates of X/Y pseudoautosomal genes;
#     averaging them in would halve those genes' expression)
#   - drop mitochondrial genes ("MT-" prefix only; the old regex
#     "^MT[-]?[A-Z0-9]+$" also removed MTOR, MTHFR, MT1X, MT2A, ...)
#   - STAR summary rows (N_unmapped etc.) have no gene_type and drop out
# ------------------------------------------------------------
read_star_tpm <- function(path) {
  first <- readLines(path, n = 1)
  skip  <- if (startsWith(first, "#")) 1 else 0     # '# gene-model: ...' comment line
  dt <- data.table::fread(path, skip = skip,
                          select = c("gene_id", "gene_name", "gene_type", "tpm_unstranded"))
  dt <- dt[gene_type %in% "protein_coding" &
             !grepl("_PAR_Y$", gene_id) &
             !grepl("^MT-", gene_name)]
  dt[, v := log2(as.numeric(tpm_unstranded) + 1)]
  dt[, .(v = mean(v, na.rm = TRUE), n_dup = .N), by = gene_name]   # remaining duplicate symbols averaged
}

n <- nrow(sel)
log_step("Reading ", n, " expression files...")
pb <- txtProgressBar(min = 0, max = n, style = 3)
expr_list <- vector("list", n)
for (i in seq_len(n)) {
  expr_list[[i]] <- read_star_tpm(sel$path[i])
  setTxtProgressBar(pb, i)
}
close(pb)

genes <- Reduce(intersect, lapply(expr_list, `[[`, "gene_name"))
log_step("Genes shared by all samples: ", length(genes))
n_dup_syms <- sum(expr_list[[1]]$n_dup > 1)
log_step("Duplicate gene symbols averaged (first file): ", n_dup_syms)

mat <- vapply(expr_list, function(dt) dt$v[match(genes, dt$gene_name)],
              numeric(length(genes)))
rownames(mat) <- genes
colnames(mat) <- sel$patient_id

zero_var <- apply(mat, 1, function(x) is.na(sd(x)) || sd(x) == 0)
log_step("Genes removed for zero variance: ", sum(zero_var))
mat <- mat[!zero_var, , drop = FALSE]
log_step("Final matrix: ", nrow(mat), " genes x ", ncol(mat), " samples")

# ------------------------------------------------------------
# 7. Clinical table aligned to matrix columns
# ------------------------------------------------------------
clinical <- sel %>%
  transmute(
    patient_id, case_id, aliquot_barcode, file_key,
    age, sex = factor(sex), vital_status,
    treatment = factor(treatment, levels = c("Combination Therapy", "Radiotherapy",
                                             "Chemotherapy", "None/Unknown")),
    grade = factor(grade),
    OS, event,
    os_valid = !is.na(OS) & OS > 0 & !is.na(event)
  )
# keep grade only if it has at least two recorded levels
if (length(unique(stats::na.omit(clinical$grade))) < 2) clinical$grade <- NULL
stopifnot(identical(clinical$patient_id, colnames(mat)))

log_step("Survival-valid samples: ", sum(clinical$os_valid), " of ", nrow(clinical),
         "; events: ", sum(clinical$event[clinical$os_valid]))
log_step("OS (months) summary: ", paste(names(summary(clinical$OS)),
                                        round(summary(clinical$OS), 1), collapse = " | "))
log_step("Treatment groups: ", paste(names(table(clinical$treatment)),
                                     table(clinical$treatment), sep = "=", collapse = ", "))
log_step("Sex: ", paste(names(table(clinical$sex, useNA = "ifany")),
                        table(clinical$sex, useNA = "ifany"), sep = "=", collapse = ", "))
log_step("Missing age: ", sum(is.na(clinical$age)))
if (!is.null(clinical$grade)) {
  log_step("Grade: ", paste(names(table(clinical$grade, useNA = "ifany")),
                            table(clinical$grade, useNA = "ifany"), sep = "=", collapse = ", "))
} else log_step("Grade: not recorded (fewer than two levels), not used")

# ------------------------------------------------------------
# 7b. Gene sets: GMT files in data/gene_sets/ first, msigdbr as fallback
# ------------------------------------------------------------
read_gmt <- function(path) {
  parts <- strsplit(readLines(path, warn = FALSE), "\t")
  sets  <- lapply(parts, function(p) unique(p[-(1:2)]))
  names(sets) <- vapply(parts, `[`, "", 1)
  sets
}
from_msigdbr <- function(collection, subcollection = NULL) {
  if (!requireNamespace("msigdbr", quietly = TRUE)) return(NULL)
  df <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", collection = collection,
                                  subcollection = subcollection), error = function(e) NULL)
  if (is.null(df)) df <- tryCatch(msigdbr::msigdbr(species = "Homo sapiens", category = collection,
                                                   subcategory = subcollection), error = function(e) NULL)
  if (is.null(df) || !nrow(df)) return(NULL)
  split(df$gene_symbol, df$gs_name)
}

gmt_dir   <- gbm_path(cfg, "data", "gene_sets")
gmt_files <- if (dir.exists(gmt_dir)) list.files(gmt_dir, pattern = "\\.gmt$", full.names = TRUE) else character()
gmt_sets  <- if (length(gmt_files)) do.call(c, lapply(gmt_files, read_gmt)) else list()

hallmark <- gmt_sets[grepl("^HALLMARK_", names(gmt_sets))]
gs_source <- "GMT files in data/gene_sets"
if (!length(hallmark)) { hallmark <- from_msigdbr("H"); gs_source <- "msigdbr" }
if (length(hallmark)) {
  log_step("Hallmark gene sets: ", length(hallmark), " (from ", gs_source, ")")
} else log_step("Hallmark gene sets: NOT FOUND. Put h.all.*.symbols.gmt in data/gene_sets/ or install msigdbr.")

# ------------------------------------------------------------
# 7c. Verhaak subtypes (GBM only): ssGSEA, z-scored per subtype, highest = call
#     One ssGSEA call scores the four signatures plus every leave-one-gene-out
#     version, so the expression ranks are computed once.
# ------------------------------------------------------------
verhaak <- NULL; verhaak_loo <- NULL
if (cohort == "GBM") {
  vpat  <- "^VERHAAK_GLIOBLASTOMA_(CLASSICAL|MESENCHYMAL|NEURAL|PRONEURAL)$"
  vsets <- gmt_sets[grepl(vpat, names(gmt_sets))]
  if (length(vsets) < 4) {
    c2 <- from_msigdbr("C2", "CGP"); if (is.null(c2)) c2 <- from_msigdbr("C2")
    if (!is.null(c2)) vsets <- c2[grepl(vpat, names(c2))]
  }
  if (length(vsets) == 4 && requireNamespace("GSVA", quietly = TRUE)) {
    names(vsets) <- tools::toTitleCase(tolower(sub("^VERHAAK_GLIOBLASTOMA_", "", names(vsets))))
    vsets <- lapply(vsets, intersect, rownames(mat))
    vsets <- vsets[order(names(vsets))]
    members <- sort(unique(unlist(vsets)))
    loo <- list()
    for (s in names(vsets)) for (g in vsets[[s]]) loo[[paste(s, g, sep = "||")]] <- setdiff(vsets[[s]], g)
    log_step("Verhaak: ", paste(names(vsets), lengths(vsets), sep = "=", collapse = ", "),
             " genes; scoring ", length(loo), " leave-one-out sets")
    
    run_ssgsea <- function(m, sets) {
      par_fun <- tryCatch(getExportedValue("GSVA", "ssgseaParam"), error = function(e) NULL)
      if (!is.null(par_fun)) GSVA::gsva(par_fun(m, sets, normalize = FALSE), verbose = FALSE)
      else GSVA::gsva(m, sets, method = "ssgsea", ssgsea.norm = FALSE, verbose = FALSE)
    }
    sc <- tryCatch(run_ssgsea(mat, c(vsets, loo)), error = function(e) { log_step("ssGSEA failed: ", conditionMessage(e)); NULL })
    if (!is.null(sc)) {
      zs <- function(v) (v - mean(v)) / stats::sd(v)
      calls <- function(m) factor(rownames(m)[apply(m, 2, which.max)], levels = names(vsets))
      as_df <- function(m) data.frame(patient_id = colnames(mat), t(m), subtype = calls(m),
                                      stringsAsFactors = FALSE, check.names = FALSE)
      full <- t(apply(sc[names(vsets), , drop = FALSE], 1, zs))
      verhaak <- as_df(full)
      verhaak_loo <- lapply(members, function(g) {
        m <- full
        for (s in names(vsets)) if (g %in% vsets[[s]]) m[s, ] <- zs(sc[paste(s, g, sep = "||"), ])
        as_df(m)
      })
      names(verhaak_loo) <- members
      log_step("Verhaak calls: ", paste(names(table(verhaak$subtype)), table(verhaak$subtype),
                                        sep = "=", collapse = ", "))
    }
  } else {
    log_step("Verhaak: skipped (need the 4 VERHAAK_GLIOBLASTOMA sets and the GSVA package)")
  }
}

# ------------------------------------------------------------
# 8. Save (atomic, versioned)
# ------------------------------------------------------------
version <- format(Sys.time(), "%Y%m%d_%H%M")
processed <- list(
  expr        = mat,        # genes x patients, raw log2(TPM+1)
  clinical    = clinical,
  gene_sets   = if (length(hallmark)) hallmark else NULL,
  verhaak     = verhaak,
  verhaak_loo = verhaak_loo,
  build_info  = list(cohort = cohort, version = version, built_at = Sys.time(),
                     r_version = R.version.string, gene_set_source = gs_source, log = build_log)
)
dir.create(processed_path(cfg), showWarnings = FALSE, recursive = TRUE)
out_rds <- processed_path(cfg, paste0("tcga_", tolower(cohort), "_rna_v", version, ".rds"))
atomic_saveRDS(processed, out_rds)
writeLines(build_log, sub("\\.rds$", "_build_log.txt", out_rds))
log_step("Saved: ", out_rds)