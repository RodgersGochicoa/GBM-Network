# ============================================================
# BUILD: TCGA-GBM RNA-seq processed object
# Run once (from the project root) whenever raw data change.
#   source("data-raw/build_processed_data.R")
# Output (on the drive): processed/tcga_gbm_rna_v<timestamp>.rds
#                        processed/tcga_gbm_rna_v<timestamp>_build_log.txt
# The object stores RAW log2(TPM+1) only. No z-scoring and no scaling
# parameters are saved (cross-cohort z-scoring is done in memory later).
# ============================================================
suppressPackageStartupMessages({
  library(data.table); library(dplyr); library(jsonlite); library(purrr)
  library(stringr);    library(tibble); library(org.Hs.eg.db); library(AnnotationDbi)
})
source("R/paths.R")

cfg     <- load_config()
rna_dir <- tcga_gbm_path(cfg, "rna")
stopifnot(dir.exists(rna_dir))

build_log <- character()
log_step <- function(...) {
  msg <- paste0(...)
  message(msg)
  build_log <<- c(build_log, msg)
}
log_step("Build started: ", format(Sys.time(), "%Y-%m-%d %H:%M:%S"))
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
    OS = OS_days / 30.44                          # months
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
# 5. Gene filters (protein-coding, no mitochondrial genes)
# ------------------------------------------------------------
gene_anno <- AnnotationDbi::select(
  org.Hs.eg.db, keys = keys(org.Hs.eg.db, keytype = "SYMBOL"),
  columns = c("SYMBOL", "GENETYPE", "CHR"), keytype = "SYMBOL"
)
protein_coding <- gene_anno$SYMBOL[gene_anno$GENETYPE == "protein-coding"]
mt_genes       <- gene_anno$SYMBOL[gene_anno$CHR %in% "MT"]
# NOTE: the old regex "^MT[-]?[A-Z0-9]+$" also removed MTOR, MTHFR, MT1X, MT2A, etc.
# Chromosome-MT symbols plus the "MT-" prefix is sufficient.
keep_genes <- setdiff(protein_coding, mt_genes)
keep_genes <- keep_genes[!grepl("^MT-", keep_genes)]
log_step("Genes allowed by filters (protein-coding, non-MT): ", length(keep_genes))

# ------------------------------------------------------------
# 6. Read expression: only the selected files
# ------------------------------------------------------------
read_star_tpm <- function(path, keep) {
  first <- readLines(path, n = 1)
  skip  <- if (startsWith(first, "#")) 1 else 0     # '# gene-model: ...' comment line
  dt <- data.table::fread(path, skip = skip, select = c("gene_name", "tpm_unstranded"))
  dt <- dt[gene_name %in% keep]
  dt[, v := log2(as.numeric(tpm_unstranded) + 1)]
  dt[, .(v = mean(v, na.rm = TRUE), n_dup = .N), by = gene_name]   # duplicate symbols averaged
}

n <- nrow(sel)
log_step("Reading ", n, " expression files...")
pb <- txtProgressBar(min = 0, max = n, style = 3)
expr_list <- vector("list", n)
for (i in seq_len(n)) {
  expr_list[[i]] <- read_star_tpm(sel$path[i], keep_genes)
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
    OS, event,
    os_valid = !is.na(OS) & OS > 0 & !is.na(event)
  )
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

# ------------------------------------------------------------
# 8. Save (atomic, versioned)
# ------------------------------------------------------------
version <- format(Sys.time(), "%Y%m%d_%H%M")
processed <- list(
  expr       = mat,        # genes x patients, raw log2(TPM+1)
  clinical   = clinical,
  build_info = list(version = version, built_at = Sys.time(),
                    r_version = R.version.string, log = build_log)
)
dir.create(processed_path(cfg), showWarnings = FALSE, recursive = TRUE)
out_rds <- processed_path(cfg, paste0("tcga_gbm_rna_v", version, ".rds"))
atomic_saveRDS(processed, out_rds)
writeLines(build_log, sub("\\.rds$", "_build_log.txt", out_rds))
log_step("Saved: ", out_rds)
