# GBM Network Dashboard — Project Overview

## Purpose

An interactive dashboard for the lab to investigate a single gene in glioblastoma. A user picks one gene and the dashboard shows whether its expression separates patients by overall survival, which expression cutoff does so most clearly, whether the effect holds after adjusting for clinical covariates and Verhaak subtype, and what biology differs between the high- and low-expression groups. Phase 1 covers TCGA-GBM bulk RNA-seq. snRNA-seq, RNA-seq-matched methylation, miRNA-seq, and the external cohorts (GLASS, CGGA) appear in the dashboard as "Coming soon" and are added in later phases.

## Design principles

**Nobody installs R or packages to use the dashboard.** Lab laptops block some of R's compiled package files (Windows Application Control blocked `vctrs.dll` and `dplyr.dll`), so any design that runs R on the laptop is fragile. The dashboard therefore runs R inside the web browser using WebAssembly (Shinylive / webR). No DLLs are installed on the laptop, so the block does not apply.

**Code lives on GitHub; data never does.** GitHub holds the code and the published dashboard. The data stays on the lab drive. When a user opens the dashboard, they load the processed data file from the drive into their own browser; the analysis runs locally on their machine and nothing is uploaded anywhere.

**Heavy work runs on Andes.** Building the processed data files, and later the methylation analyses, run on the HPC in one shared conda environment. Only the maintainer runs these jobs. Users only ever touch the browser dashboard.

**No private paths on GitHub.** The network path to the drive appears only in `config.local.yml`, which is gitignored. The browser dashboard never needs the path at all, because the user picks the data file with a file dialog.

## How a lab member uses it

1. Connect to the VPN or lab Wi-Fi.
2. Open the dashboard link (a bookmark or desktop shortcut to the GitHub Pages site).
3. Click **Load data** and select the current `tcga_gbm_rna_v<version>.rds` from `GBM_Network/processed/` on the drive.
4. Pick a gene and work through the analysis.
5. Download figures and tables. With the browser set to "ask where to save", the save dialog lets the user choose any folder, including one on the drive.

## Analysis flow (Phase 1, TCGA-GBM RNA-seq)

**Input.** One gene at a time, chosen from a searchable list of genes in the expression matrix. Expression is log2(TPM+1) from GDC STAR files, restricted to protein-coding, non-mitochondrial genes, primary tumors only, one sample per patient.

**Cutoff scan.** Five binary splits are computed: Q4 vs Q1–Q3, Q1 vs Q2–Q4, median, T3 vs T1–T2, and T1 vs T2–T3. Each split is defined by value (High is above the cutoff, Low is at or below it), and the number of patients per group is always shown, with a warning when ties make the groups unbalanced. For each split the dashboard shows a Kaplan–Meier curve with its log-rank p-value, plus a summary table.

**Multiple-testing caution.** Every split shows its raw log-rank p, a Holm-adjusted p across the five splits, and a permutation-adjusted p (the observed minimum p compared against the minimum p from shuffled survival data). A persistent note explains that choosing the best of five cutoffs inflates significance, and points to the continuous Cox model as the cutoff-free reference.

**Cox models.** For each split, six models are fitted: binary and continuous expression, each unadjusted, adjusted for age, sex and treatment, and adjusted for those plus Verhaak subtype. Each row reports HR, 95% CI, p-value, n, events and a proportional-hazards check. Treatment has four levels (Combination Therapy as reference, Radiotherapy, Chemotherapy, None/Unknown).

**Verhaak subtype.** ssGSEA scores for the MSigDB Verhaak glioblastoma gene sets, z-scored per subtype across samples, with the highest score assigned as the subtype. When the query gene is itself in a signature, a version computed without that gene is used, so the adjustment is not circular. These are precomputed during the build so the browser does not need GSVA or msigdbr.

**Selected split.** After reviewing the scan, the user picks one split and sees the violin plot, the Kaplan–Meier curve, the Cox models (binary and continuous, adjusted and unadjusted), the differential expression volcano plot with counts of significantly up- and down-regulated genes (FDR < 0.05, |log2FC| > 1), and Hallmark GSEA ranked by the limma moderated t-statistic. Plot styling follows the lab's existing figures (blue for low, red for high, `theme_pub`).

**Downloads.** Every figure (PNG, PDF, SVG) and table (CSV) can be downloaded, along with an "everything for this analysis" bundle that includes a text file recording the gene, split, data version and parameters. Z-scored values and scaling parameters are used internally for cross-cohort comparisons and are never offered for download.

## GitHub repository layout

```
gbm-network/
├── README.md                         how to open the dashboard; how to rebuild data
├── docs/
│   └── PROJECT_OVERVIEW.md           this document
├── app/                              the dashboard (Shiny, exported to Shinylive)
│   ├── app.R
│   ├── R/
│   │   ├── cutoffs.R                 the five splits, tie handling
│   │   ├── survival.R                KM, log-rank, Cox models, PH check
│   │   ├── multiple_testing.R        Holm + permutation min-p
│   │   ├── de_gsea.R                 limma, fgsea
│   │   ├── plots.R                   theme_pub, palettes, all figure functions
│   │   └── export.R                  figure/table downloads, analysis bundle
│   └── modules/
│       ├── mod_data_load.R           file picker, validation, progress bar
│       ├── mod_gene_input.R
│       ├── mod_cutoff_scan.R
│       ├── mod_selected_split.R
│       ├── mod_de_gsea.R
│       └── mod_coming_soon.R
├── pipeline/                         runs on Andes only
│   ├── R/
│   │   └── paths.R                   config + path helpers
│   ├── build_tcga_gbm_rna.R          was data-raw/build_processed_data.R
│   ├── slurm/
│   │   └── build_tcga_gbm_rna.sbatch was data-raw/build_gbm.sbatch
│   ├── environment.yml               conda environment for the pipeline
│   ├── conda-linux-64.lock           exact package versions (generated)
│   ├── config.yml                    placeholders only
│   └── config.local.example.yml      template for the real paths
├── .github/
│   └── workflows/
│       └── deploy.yml                exports app/ with Shinylive and publishes to GitHub Pages
└── .gitignore                        excludes config.local.yml, data, *.rds, *.csv, *.tsv
```

Files retired from the earlier setup: `data-raw/install_packages_andes.R` (replaced by the conda environment) and the planned Windows launcher (not needed, since the dashboard opens in a browser).

## Lab drive layout

```
GBM_Network/
├── data/                             raw downloads, unchanged
│   ├── TCGA_GBM/
│   │   ├── RNA/                      all_samples/, clinical/clinical.tsv, biospecimen/, metadata.cart.json
│   │   ├── Methylation/              same structure (Phase 2)
│   │   ├── miRNA/                    same structure (Phase 2)
│   │   └── ...                       copy number, WXS (not planned yet)
│   ├── TCGA_LGG/  GLASS/  CGGA/  snRNA/
├── processed/                        build outputs the dashboard loads
│   ├── tcga_gbm_rna_v<version>.rds
│   └── tcga_gbm_rna_v<version>_build_log.txt
├── results/                          precomputed HPC outputs (Phase 2+)
├── envs/
│   └── gbm-dashboard/                shared conda environment (maintainer updates only)
└── pipeline/                         git clone of the repo, used to run builds on Andes
```

## What the processed data file contains

`tcga_gbm_rna_v<version>.rds` is a single R list with the expression matrix (genes × patients, raw log2(TPM+1)), the clinical table (patient ID, age, sex, treatment, OS in months, event, a survival-validity flag), the gene sets the browser needs (Hallmark for GSEA, Verhaak signatures), the precomputed Verhaak subtype calls (overall and leave-one-gene-out), and build information (version, date, sample counts at every filtering step). One file makes the dashboard's load step simple and guarantees every analysis in a session uses the same data version.

## Maintainer workflow

To rebuild the data after new downloads: log in to Andes, `git pull` in `GBM_Network/pipeline/`, and run `sbatch slurm/build_tcga_gbm_rna.sbatch`. Check the build log, then tell the lab the new version is in `processed/`.

To update the dashboard: edit code in `app/`, commit and push. GitHub Actions re-exports the app and republishes the site automatically. Lab members get the new version the next time they open the link.

## Known risks and how they are handled

**Package availability in the browser.** Not every R package has a WebAssembly build. survival and ggplot2 do; limma, fgsea and survminer need to be confirmed. Phase 0 tests this before any analysis code is written. Fallbacks exist for each: Kaplan–Meier curves can be drawn directly with ggplot2, gene sets and Verhaak calls are precomputed, and if limma or fgsea are unavailable the alternative is to precompute or to host the dashboard on Andes instead.

**Speed in the browser.** Survival models and limma on about 170 samples should take seconds; the permutation p-value is the slowest step and shows a progress bar. Methylation-scale analyses are too large for a browser and will run on Andes, with the dashboard loading their precomputed results.

**Fallback architecture.** If browser R proves unworkable, the same `app/` code runs unchanged as a normal Shiny app on Andes inside the conda environment, opened from a laptop through an SSH tunnel using the SSH client built into Windows.

## Roadmap

**Phase 0 — feasibility.** A minimal Shinylive app on GitHub Pages that loads the processed `.rds` and draws one Kaplan–Meier curve, plus a check of which required packages load in the browser.

**Phase 1 — TCGA-GBM RNA-seq.** Finish the build (gene sets and Verhaak calls added), then the cutoff scan, Cox models, selected-split view, DE and GSEA, downloads, and "Coming soon" tabs.

**Phase 2 — matched methylation and miRNA.** HPC jobs precompute results into `results/`; the dashboard adds panels for the selected split.

**Phase 3 — external cohorts and snRNA-seq.** GLASS and CGGA with per-cohort cutoffs (fixed z-score cutoffs optional), and snRNA-seq panels.