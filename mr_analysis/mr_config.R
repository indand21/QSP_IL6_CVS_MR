#' MR Analysis Configuration
#'
#' Centralized configuration for the Mendelian Randomization pipeline.
#' Contains exposure/outcome IDs, analysis parameters, and method settings.
#'
#' @export
#' @examples
#' source("mr_analysis/mr_config.R")
#' print(mr_config$exposure_id)

# ==============================================================================
# MR Configuration
# ==============================================================================

mr_config <- list()

# ---- Exposure ----
mr_config$exposure_id <- "prot-a-1540"  # Sun et al. 2018 plasma pQTL (IL6R)
mr_config$exposure_ids <- list(
  sIL6R_protein = mr_config$exposure_id
)

# ---- Outcome IDs ----
mr_config$outcome_ids <- list(
  CAD             = "ieu-a-7",              # CARDIoGRAMplusC4D (Ncases=60,801)
  HF              = "ebi-a-GCST009541",      # Shah et al. 2020 (Ncases=47,309)
  Stroke          = "ebi-a-GCST005838",      # MEGASTROKE multiancestry (study-wide Ncases=67,162)
  Stroke_ischemic = "ebi-a-GCST006908",      # MEGASTROKE ischemic (Ncases=34,217)
  LDL             = "ieu-b-110",             # UK Biobank (N=440,546)
  HDL             = "ieu-b-109",             # UK Biobank (N=403,943)
  Triglycerides   = "ieu-b-111",             # UK Biobank (N=441,016)
  Infection       = "ebi-a-GCST90038709"     # Bacterial infection (Ncases=4,920)
)

# ---- Instrument Selection Parameters ----
mr_config$instrument <- list(
  pval_threshold    = 1e-5,
  cis_window_kb     = 1000,
  il6r_gene_region  = c(154400000, 154480000),
  ld_r2_threshold   = 0.01,
  ld_population     = "EUR",
  f_stat_threshold  = 10,
  maf_threshold     = 0.01
)

# ---- Harmonization Parameters ----
mr_config$harmonization <- list(
  action_on_palindromic = "guess",
  maf_threshold         = 0.42,
  min_overlap_snps      = 1
)

# ---- MR Analysis Parameters ----
mr_config$mr_analysis <- list(
  methods = c(
    "mr_ivw",
    "mr_egger_regression",
    "mr_weighted_median",
    "mr_simple_mode",
    "mr_weighted_mode"
  ),
  mvmr_methods = c("mvmr_ivw"),
  use_random_effects_if_heterogeneous = TRUE
)

# ---- Sensitivity Analysis Parameters ----
mr_config$sensitivity <- list(
  mrpresso_alpha      = 0.05,
  mrpresso_nb_rounds  = 5000,       # FIX: increased from 500 to 5000 for stable p-values
  heterogeneity_test  = TRUE,
  pleiotropy_test     = TRUE,
  leave_one_out       = TRUE,
  colocalization      = TRUE,
  coloc_prior1        = 1e-4,
  coloc_prior2        = 1e-4,
  coloc_prior12       = 1e-5
)

# ---- Output Settings ----
mr_config$output <- list(
  results_dir     = "output",
  figures_dir     = "figures",
  save_plots      = TRUE,
  plot_dpi        = 300,
  plot_format     = "png",
  plot_width      = 8,
  plot_height     = 5
)

mr_config$paths <- list(
  output         = mr_config$output$results_dir,
  figures        = mr_config$output$figures_dir,
  data_processed = file.path("data", "processed"),
  instruments    = file.path("data", "processed", "instruments")
)

message("MR configuration loaded successfully.")
message(sprintf("  Exposure: %s", mr_config$exposure_id))
message(sprintf("  Outcomes: %d", length(mr_config$outcome_ids)))
message(sprintf("  MR methods: %d", length(mr_config$mr_analysis$methods)))
