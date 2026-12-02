# ============================================================
# Config + path helpers
# Run from the project root (the folder containing config.yml).
# ============================================================

load_config <- function(app_dir = getwd()) {
  base_file  <- file.path(app_dir, "config.yml")
  local_file <- file.path(app_dir, "config.local.yml")
  if (!file.exists(base_file)) stop("config.yml not found in: ", app_dir)

  cfg <- yaml::read_yaml(base_file)
  if (file.exists(local_file)) {
    cfg <- utils::modifyList(cfg, yaml::read_yaml(local_file))
  }
  
  # Platform-aware data root (Windows lab PCs vs. Linux on Andes).
  # LAB_DATA_ROOT environment variable overrides both.
  platform <- if (.Platform$OS.type == "windows") "windows" else "linux"
  env_root <- Sys.getenv("LAB_DATA_ROOT", unset = "")
  root <- if (nzchar(env_root)) env_root else cfg$data_root[[platform]]
  if (!is.null(root)) root <- gsub("\\\\", "/", root)   # add this line
  
  if (is.null(root) || grepl("CHANGE_ME", root, fixed = TRUE)) {
    stop("Data root is not configured for platform '", platform, "'.\n",
         "Create config.local.yml (see config.local.example.yml) or set LAB_DATA_ROOT.")
  }
  if (!dir.exists(root)) {
    stop("Data root not reachable: ", root,
         "\nAre you connected to the VPN / lab network and signed in to the drive?")
  }
  cfg$data_root_resolved <- root
  cfg
}

# <data_root>/...
gbm_path <- function(cfg, ...) file.path(cfg$data_root_resolved, ...)

# <data_root>/data/TCGA_GBM/<modality>/...
tcga_gbm_path <- function(cfg, modality = c("rna", "methylation", "mirna"), ...) {
  modality <- match.arg(modality)
  gbm_path(cfg, cfg$tcga_gbm$base, cfg$tcga_gbm$modalities[[modality]], ...)
}

processed_path <- function(cfg, ...) gbm_path(cfg, cfg$processed_dir, ...)
cache_path     <- function(cfg, ...) gbm_path(cfg, cfg$cache_dir, ...)

# Newest versioned processed file, e.g. tcga_gbm_rna_v20261202_1530.rds
latest_processed <- function(cfg, prefix = "tcga_gbm_rna") {
  f <- list.files(processed_path(cfg), pattern = paste0("^", prefix, "_v.*\\.rds$"),
                  full.names = TRUE)
  if (!length(f)) stop("No processed file found for '", prefix, "'. Run data-raw/build_processed_data.R first.")
  sort(f, decreasing = TRUE)[1]
}

# Atomic write: write to a temp file, then rename, so other users never read a half-written file.
atomic_saveRDS <- function(object, path) {
  tmp <- paste0(path, ".tmp_", Sys.getpid())
  saveRDS(object, tmp)
  if (!file.rename(tmp, path)) {
    file.copy(tmp, path, overwrite = TRUE); unlink(tmp)
  }
  invisible(path)
}
