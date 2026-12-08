#' Run Integration and Simulation Pipeline
#'
#' Executes the remaining study components:
#' 1. MR-to-QSP parameter mapping
#' 2. Sobol sensitivity analysis
#' 3. SUMMACTA IV-arm CRP calibration
#' 4. Dose-response simulation
#' 5. Virtual cohort simulation
#' 6. Modality comparison
#' 7. Safety analysis
#' 8. Final results synthesis

cat("=============================================================\n")
cat("  MR-QSP Integration & Simulation Pipeline\n")
cat("  2-year chronic simulation with parallel processing\n")
cat("=============================================================\n\n")

# ---- Setup parallel backend ----
has_future <- requireNamespace("future.apply", quietly = TRUE)
if (has_future) {
  n_cores <- parallel::detectCores()
  n_workers <- min(n_cores - 1, 16)
  cat(sprintf("Parallel backend: future.apply (%d/%d cores)\n", n_workers, n_cores))
} else {
  cat("Parallel backend: sequential (install future.apply for speedup)\n")
}
cat("\n")

# Load JWT token for MR data access
renviron_path <- file.path(getwd(), ".Renviron")
if (file.exists(renviron_path)) {
  lines <- readLines(renviron_path, warn = FALSE)
  jwt_line <- grep("^OPENGWAS_JWT=", lines, value = TRUE)
  if (length(jwt_line) > 0) {
    Sys.setenv(OPENGWAS_JWT = sub("^OPENGWAS_JWT=", "", jwt_line[1]))
    cat("JWT token loaded\n")
  }
}

# Source MR config and load MR results
source("mr_analysis/mr_config.R")

# Load QSP config
source("qsp_model/qsp_config.R")
source("qsp_model/qsp_main.R")

cat("\n")

# ==============================================================================
# Helper: Read MR results from the MR pipeline output
# ==============================================================================
read_mr_results <- function() {
  mr_csv <- "output/mr_results.csv"
  if (!file.exists(mr_csv)) {
    stop("MR results not found at ", mr_csv, ". Run run_mr_pipeline.R first.")
  }
  mr <- read.csv(mr_csv, stringsAsFactors = FALSE)
  # Convert to format expected by integration: outcome, beta, se
  # Use IVW results only
  mr_ivw <- mr[grepl("Inverse variance", mr$method, ignore.case = TRUE), ]
  out <- data.frame(
    outcome = mr_ivw$outcome_name,
    beta    = mr_ivw$b,
    se      = mr_ivw$se,
    stringsAsFactors = FALSE
  )
  cat(sprintf("  Loaded %d MR outcomes from %s\n", nrow(out), mr_csv))
  out
}

# ==============================================================================
# Step 1: MR-to-QSP Parameter Mapping
# ==============================================================================
cat("=============================================================\n")
cat("  Step 1: MR-to-QSP Parameter Mapping\n")
cat("=============================================================\n\n")

source("integration/mr_qsp_mapping.R")

mr_results <- read_mr_results()
cat("\n")

# Map to QSP parameters
mapping_result <- map_mr_to_qsp(
  mr_results = mr_results,
  baseline_params = qsp_config$parameters
)

if (!is.null(mapping_result$mapped_params)) {
  cat("\nMR-to-QSP mapping complete:\n")
  if (nrow(mapping_result$mapping_log) > 0) {
    print(mapping_result$mapping_log[, c("mr_outcome", "qsp_param", "beta", "fold_change", "bounded")])
  }
  # Save mapped parameters
  saveRDS(mapping_result, "output/mr_qsp_mapping.rds")
  cat("  Mapping saved to output/mr_qsp_mapping.rds\n")
  
  # Apply mapped parameters to qsp_config for downstream simulations
  for (pname in names(mapping_result$mapped_params)) {
    if (pname %in% names(qsp_config$parameters)) {
      old_val <- qsp_config$parameters[[pname]]
      new_val <- mapping_result$mapped_params[[pname]]
      if (!isTRUE(all.equal(old_val, new_val))) {
        qsp_config$parameters[[pname]] <- new_val
        cat(sprintf("  MR-adjusted: %s = %.4g -> %.4g\n", pname, old_val, new_val))
      }
    }
  }
} else {
  cat("  WARNING: MR mapping failed, using baseline parameters\n")
  mapping_result <- list(
    mapped_params = qsp_config$parameters,
    mapping_log = data.frame(),
    warnings = "Mapping failed"
  )
}

cat("\n")

# ==============================================================================
# Step 2: Propagate MR Uncertainty
# ==============================================================================
cat("=============================================================\n")
cat("  Step 2: MR Uncertainty Propagation\n")
cat("=============================================================\n\n")

# Use smaller n_samples for speed
mc_result <- propagate_mr_uncertainty(
  mr_results = mr_results,
  baseline_params = qsp_config$parameters,
  n_samples = 200
)

if (!is.null(mc_result$summary)) {
  cat("\nUncertainty propagation summary:\n")
  print(mc_result$summary[, c("parameter", "mean", "median", "q2.5", "q97.5", "cv")])
  saveRDS(mc_result, "output/mr_uncertainty_posterior.rds")
  cat("  Posterior samples saved to output/mr_uncertainty_posterior.rds\n")
}

cat("\n")

# ==============================================================================
# Step 3: Sobol Sensitivity Analysis (Morris screening before targeted Sobol)
# ==============================================================================
cat("=============================================================\n")
cat("  Step 3: Sobol Global Sensitivity Analysis\n")
cat("=============================================================\n\n")

source("integration/sensitivity_analysis.R")
source("integration/morris_screening.R")

# Phase 1: Morris screening (about 400 model runs for 15 params)
morris_result <- tryCatch({
  run_morris_screening(
    output_variable = "CRP",
    n_trajectories = 20,
    n_levels = 4,
    time_point = 72
  )
}, error = function(e) {
  cat("  Morris screening failed:", e$message, "\n")
  NULL
})

# Phase 2: Sobol only on influential parameters (5-10x faster than full Sobol)
if (!is.null(morris_result) && length(morris_result$influential) >= 2) {
  influential <- morris_result$influential
  cat(sprintf("  Morris identified %d influential parameters: %s\n",
              length(influential), paste(influential, collapse = ", ")))

  # Build reduced parameter ranges for Sobol
  baseline <- qsp_config$parameters
  reduced_ranges <- purrr::map(influential, function(pn) {
    bl <- baseline[[pn]]
    if (is.null(bl)) return(NULL)
    c(bl * 0.5, bl * 1.5)
  })
  names(reduced_ranges) <- influential
  reduced_ranges <- purrr::compact(reduced_ranges)

  sobol_result <- tryCatch({
    run_sobol_analysis(
      output_variable = "CRP",
      n_samples = 50,
      parameter_ranges = reduced_ranges,
      time_point = 72
    )
  }, error = function(e) {
    cat("  Sobol analysis failed:", e$message, "\n")
    list(ranked_table = NULL)
  })
} else {
  cat("  Morris screening returned no influential parameters. Running full Sobol on all params...\n")
  sobol_result <- tryCatch({
    run_sobol_analysis(
      output_variable = "CRP",
      n_samples = 50,
      time_point = 72
    )
  }, error = function(e) {
    cat("  Sobol analysis failed:", e$message, "\n")
    list(ranked_table = NULL)
  })
}

if (!is.null(sobol_result$ranked_table)) {
  cat("\nSobol sensitivity results:\n")
  print(sobol_result$ranked_table[, c("parameter", "S_first", "S_total", "influence")])
  plot_sobol_results(sobol_result)
  saveRDS(sobol_result, "output/sobol_sensitivity.rds")
}

cat("\n")

# ==============================================================================
# Fit to the clinical CRP observations, then reuse that saved fit in all chronic analyses.
source("run_validation.R")
source("run_bayesian_calibration.R")
source("run_chronic_study.R")
source("integration/chronic_morris.R")
source("validation/external_benchmarks.R")
source("mr_analysis/audit_study_sources.R")
source("validation/report_audit.R")
