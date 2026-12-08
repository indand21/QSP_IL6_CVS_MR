# Integration Tests
#
# Tests for the full MR-to-QSP pipeline integration, including:
#   - MR-to-QSP mapping produces valid parameters
#   - MR uncertainty propagation produces distributions
#   - Bayesian calibration setup is valid
#   - Sensitivity analysis produces Sobol indices
#   - Full end-to-end pipeline coherence
#
# These tests verify that components work together correctly, not just
# in isolation.

library(testthat)

# Determine project root
this_file <- tryCatch(
  rstudioapi::getSourceEditorContext()$path,
  error = function(e) NULL
)
if (is.null(this_file)) {
  project_root <- if (basename(getwd()) == "tests") dirname(getwd()) else getwd()
} else {
  project_root <- dirname(dirname(this_file))
}

# Helper to source scripts with robust path resolution
.source_file <- function(subdir, filename) {
  candidates <- c(
    file.path(project_root, subdir, filename),
    file.path(getwd(), subdir, filename)
  )
  for (cand in candidates) {
    if (file.exists(cand)) {
      source(cand, local = FALSE)
      return(invisible(TRUE))
    }
  }
  warning("Could not find script: ", file.path(subdir, filename))
  invisible(FALSE)
}

# ==============================================================================
# Test: MR-to-QSP Mapping Produces Valid Parameters
# ==============================================================================

test_that("MR-to-QSP mapping produces valid parameters", {

  # Source QSP config first
  .source_file("qsp_model", "qsp_config.R")
  expect_true(exists("qsp_config"), info = "qsp_config should be available")

  # Source MR-to-QSP mapping
  .source_file("integration", "mr_qsp_mapping.R")
  expect_true(exists("map_mr_to_qsp"),
              info = "map_mr_to_qsp function should exist")

  # Create mock MR results covering key outcomes
  mr_results <- data.frame(
    outcome = c("sIL6R", "CRP", "Fibrinogen", "CAD", "LDL", "Infection"),
    beta    = c(-0.15, 0.20, 0.10, 0.08, 0.12, 0.05),
    se      = c(0.05, 0.08, 0.04, 0.03, 0.06, 0.02),
    stringsAsFactors = FALSE
  )

  result <- tryCatch(
    map_mr_to_qsp(mr_results, qsp_config$parameters),
    error = function(e) NULL
  )

  expect_false(is.null(result),
               info = "MR-to-QSP mapping should complete successfully")

  if (!is.null(result)) {
    expect_true("mapped_params" %in% names(result),
                info = "result should contain 'mapped_params'")
    expect_true("mapping_log" %in% names(result),
                info = "result should contain 'mapping_log'")

    mapped <- result$mapped_params
    expect_true(is.list(mapped),
                info = "mapped_params should be a list")

    # Check that key QSP parameters are mapped
    expected_mappings <- c(
      "k_shed",        # from sIL6R
      "k_CRP_syn",     # from CRP
      "k_Fib_syn",     # from Fibrinogen
      "k_Mac_recruit", # from CAD
      "k_stat3_act"    # from Infection
    )

    for (param in expected_mappings) {
      expect_true(param %in% names(mapped),
                  info = sprintf("mapped params should contain '%s'", param))
      expect_true(mapped[[param]] > 0,
                  info = sprintf("mapped '%s' should be positive", param))
    }

    # Mapping log should have audit trail
    log_df <- result$mapping_log
    if (is.data.frame(log_df) && nrow(log_df) > 0) {
      expect_true("mr_outcome" %in% names(log_df),
                  info = "mapping log should contain 'mr_outcome'")
      expect_true("qsp_param" %in% names(log_df),
                  info = "mapping log should contain 'qsp_param'")
      expect_true("fold_change" %in% names(log_df),
                  info = "mapping log should contain 'fold_change'")

      # Fold changes should be within bounds (0.1x to 10x)
      expect_true(all(log_df$fold_change >= 0.09, na.rm = TRUE),
                  info = "fold changes should be >= 0.1x baseline")
      expect_true(all(log_df$fold_change <= 10.1, na.rm = TRUE),
                  info = "fold changes should be <= 10x baseline")
    }
  }
})

# ==============================================================================
# Test: MR Uncertainty Propagation Produces Distributions
# ==============================================================================

test_that("MR uncertainty propagation produces distributions", {

  .source_file("qsp_model", "qsp_config.R")
  .source_file("integration", "mr_qsp_mapping.R")

  expect_true(exists("propagate_mr_uncertainty"),
              info = "propagate_mr_uncertainty function should exist")

  mr_results <- data.frame(
    outcome = c("sIL6R", "CRP"),
    beta    = c(-0.15, 0.20),
    se      = c(0.05, 0.08),
    stringsAsFactors = FALSE
  )

  result <- tryCatch(
    propagate_mr_uncertainty(
      mr_results,
      qsp_config$parameters,
      n_samples = 50,  # Small sample for test speed
      seed = 20260509
    ),
    error = function(e) NULL
  )

  expect_false(is.null(result),
               info = "uncertainty propagation should complete")

  if (!is.null(result)) {
    expect_true("posterior_samples" %in% names(result),
                info = "result should contain 'posterior_samples'")
    expect_true("summary" %in% names(result),
                info = "result should contain 'summary'")

    # Posterior samples should be a data.frame with multiple rows
    samples <- result$posterior_samples
    if (!is.null(samples)) {
      expect_true(is.data.frame(samples),
                  info = "posterior_samples should be a data.frame")
      expect_true(nrow(samples) >= 10,
                  info = "should have multiple posterior samples")
      expect_true(ncol(samples) >= 1,
                  info = "should have at least one parameter column")

      # All sample values should be positive
      sample_vals <- unlist(samples)
      sample_vals <- sample_vals[is.numeric(sample_vals)]
      expect_true(all(sample_vals > 0, na.rm = TRUE),
                  info = "posterior samples should be positive")
    }

    # Summary should have distribution statistics
    summary_df <- result$summary
    if (!is.null(summary_df) && is.data.frame(summary_df)) {
      expect_true("parameter" %in% names(summary_df),
                  info = "summary should contain 'parameter'")
      expect_true("mean" %in% names(summary_df),
                  info = "summary should contain 'mean'")
      expect_true("sd" %in% names(summary_df),
                  info = "summary should contain 'sd'")

      # SD should be positive (there should be uncertainty)
      sd_vals <- summary_df$sd
      expect_true(all(sd_vals > 0, na.rm = TRUE),
                  info = "parameter SDs should be positive")
    }
  }
})

# ==============================================================================
# Test: Bayesian Calibration Setup is Valid
# ==============================================================================

test_that("Bayesian calibration setup is valid", {

  .source_file("qsp_model", "qsp_config.R")
  .source_file("integration", "bayesian_calibration.R")

  expect_true(exists("create_mr_priors"),
              info = "create_mr_priors function should exist")
  expect_true(exists("generate_stan_model"),
              info = "generate_stan_model function should exist")

  # Test prior creation
  mr_results <- data.frame(
    outcome = c("CRP", "sIL6R"),
    beta    = c(0.20, -0.15),
    se      = c(0.08, 0.05),
    stringsAsFactors = FALSE
  )

  priors <- tryCatch(
    create_mr_priors(mr_results, qsp_config$parameters),
    error = function(e) NULL
  )

  expect_false(is.null(priors),
               info = "prior creation should complete")

  if (!is.null(priors)) {
    expect_true(is.list(priors),
                info = "priors should be a list")
    expect_true(length(priors) > 0,
                info = "should have at least one prior")

    # Each prior should have required fields
    for (param_name in names(priors)) {
      prior <- priors[[param_name]]
      expect_true("param" %in% names(prior),
                  info = sprintf("prior '%s' should have 'param'", param_name))
      expect_true("prior_dist" %in% names(prior),
                  info = sprintf("prior '%s' should have 'prior_dist'", param_name))
      expect_true("mu" %in% names(prior),
                  info = sprintf("prior '%s' should have 'mu'", param_name))
      expect_true("sigma" %in% names(prior),
                  info = sprintf("prior '%s' should have 'sigma'", param_name))
    }
  }

  # Test Stan model code generation
  if (!is.null(priors)) {
    param_names <- names(priors)
    stan_code <- tryCatch(
      generate_stan_model(param_names = param_names, priors = priors),
      error = function(e) NULL
    )

    expect_false(is.null(stan_code),
                 info = "Stan code generation should complete")

    if (!is.null(stan_code)) {
      expect_true(is.character(stan_code),
                  info = "Stan code should be a character string")
      expect_true(nchar(stan_code) > 100,
                  info = "Stan code should be non-trivial")

      # Should contain required Stan blocks
      expect_true(grepl("data \\{", stan_code),
                  info = "Stan code should contain 'data' block")
      expect_true(grepl("parameters \\{", stan_code),
                  info = "Stan code should contain 'parameters' block")
      expect_true(grepl("model \\{", stan_code),
                  info = "Stan code should contain 'model' block")
    }
  }

  # Test calibration function exists and runs in placeholder mode
  expect_true(exists("run_bayesian_calibration"),
              info = "run_bayesian_calibration function should exist")

  cal_result <- tryCatch(
    run_bayesian_calibration(
      mr_priors = priors,
      n_chains = 1,
      n_iter = 100,
      run_mcmc = FALSE,  # Placeholder mode
      seed = 20260509
    ),
    error = function(e) NULL
  )

  expect_false(is.null(cal_result),
               info = "calibration placeholder should complete")

  if (!is.null(cal_result)) {
    expect_true("posterior_samples" %in% names(cal_result),
                info = "calibration result should contain 'posterior_samples'")
    expect_true("diagnostics" %in% names(cal_result),
                info = "calibration result should contain 'diagnostics'")
    expect_true(isTRUE(cal_result$is_placeholder),
                info = "run_mcmc = FALSE should be labeled as placeholder")
    expect_equal(cal_result$calibration_type, "placeholder_prior_predictive",
                 info = "placeholder calibration should not be labeled as MCMC calibration")
    expect_equal(cal_result$diagnostics$diagnostic_status, "not_applicable_placeholder",
                 info = "MCMC diagnostics should be marked not applicable for placeholders")
  }

  real_cal <- tryCatch(
    run_bayesian_calibration(
      clinical_data = data.frame(
        week = c(4, 24),
        observed_reduction_pct = c(90.6, 93.8),
        se_reduction_pct = c(5, 5),
        stringsAsFactors = FALSE
      ),
      mr_priors = priors,
      backend = "full_qsp_map",
      run_mcmc = TRUE,
      calibration_params = c("k_stat3_base", "TCZ_trans_inhibit_factor", "Emax_TCZ"),
      n_samples = 20,
      maxit = 3,
      seed = 20260509
    ),
    error = function(e) NULL
  )

  expect_false(is.null(real_cal),
               info = "full-QSP MAP calibration should complete")
  expect_false(isTRUE(real_cal$is_placeholder),
               info = "full-QSP MAP calibration should not be labeled placeholder")
  expect_equal(real_cal$calibration_type, "full_qsp_map")
  expect_true("predicted_reduction_pct" %in% names(real_cal$predictions),
              info = "full-QSP calibration should return prediction audit table")
})

# ==============================================================================
# Test: Sensitivity Analysis Produces Sobol Indices
# ==============================================================================

test_that("sensitivity analysis produces Sobol indices", {

  # Skip if sensitivity package not installed
  if (!requireNamespace("sensitivity", quietly = TRUE)) {
    skip("sensitivity package not installed")
  }

  if (!requireNamespace("lhs", quietly = TRUE)) {
    skip("lhs package not installed")
  }

  .source_file("qsp_model", "qsp_config.R")
  .source_file("qsp_model", "qsp_main.R")
  .source_file("integration", "sensitivity_analysis.R")

  expect_true(exists("run_sobol_analysis"),
              info = "run_sobol_analysis function should exist")

  # Use a small parameter set for test speed
  param_ranges <- list(
    k_CRP_syn   = c(2.5, 7.5),
    k_CRP_deg   = c(0.015, 0.045),
    k_stat3_act = c(0.25, 0.75)
  )

  result <- tryCatch(
    run_sobol_analysis(
      output_variable = "CRP",
      n_samples = 50,  # Small sample for test speed
      parameter_ranges = param_ranges,
      time_point = 72,
      seed = 20260509,
      verbose = FALSE
    ),
    error = function(e) NULL
  )

  expect_false(is.null(result),
               info = "Sobol analysis should complete")

  if (!is.null(result)) {
    expect_true("ranked_table" %in% names(result),
                info = "result should contain 'ranked_table'")

    ranked <- result$ranked_table
    expect_false(is.null(ranked),
                 info = "ranked_table should not be NULL when Sobol analysis completes")
    expect_true(is.data.frame(ranked),
                info = "ranked table should be a data.frame")
    expect_true(nrow(ranked) >= 1,
                info = "ranked table should have at least one parameter")
    expect_true("parameter" %in% names(ranked),
                info = "ranked table should contain 'parameter'")

    # Should have Sobol indices
    has_first <- "S_first" %in% names(ranked)
    has_total <- "S_total" %in% names(ranked)
    expect_true(has_first || has_total,
                info = "ranked table should contain Sobol indices")

    if (has_first) {
      s_first <- ranked$S_first
      s_first <- s_first[!is.na(s_first)]
      if (length(s_first) > 0) {
        expect_true(all(s_first >= -0.01, na.rm = TRUE),
                    info = "first-order indices should be >= 0")
        expect_true(all(s_first <= 1.01, na.rm = TRUE),
                    info = "first-order indices should be <= 1")
      }
    }

    if (has_total) {
      s_total <- ranked$S_total
      s_total <- s_total[!is.na(s_total)]
      if (length(s_total) > 0) {
        expect_true(all(s_total >= -0.01, na.rm = TRUE),
                    info = "total-order indices should be >= 0")
        expect_true(all(s_total <= 1.01, na.rm = TRUE),
                    info = "total-order indices should be <= 1")
      }
    }
  }
})

# ==============================================================================
# Test: Full MR-to-QSP Pipeline is Coherent (End-to-End)
# ==============================================================================

test_that("full MR-to-QSP pipeline is coherent end-to-end", {

  # Source all required components
  .source_file("qsp_model", "qsp_config.R")
  .source_file("qsp_model", "qsp_main.R")
  .source_file("integration", "mr_qsp_mapping.R")
  .source_file("integration", "bayesian_calibration.R")

  # Step 1: Define MR results
  mr_results <- data.frame(
    outcome = c("sIL6R", "CRP", "CAD"),
    beta    = c(-0.15, 0.20, 0.08),
    se      = c(0.05, 0.08, 0.04),
    stringsAsFactors = FALSE
  )

  # Step 2: Map MR to QSP parameters
  mapping_result <- tryCatch(
    map_mr_to_qsp(mr_results, qsp_config$parameters),
    error = function(e) NULL
  )

  expect_false(is.null(mapping_result),
               info = "MR-to-QSP mapping should succeed")
  expect_false(is.null(mapping_result$mapped_params),
               info = "mapped parameters should not be NULL")

  # Step 3: Create priors from MR results
  priors <- tryCatch(
    create_mr_priors(mr_results, qsp_config$parameters),
    error = function(e) NULL
  )

  expect_false(is.null(priors),
               info = "MR prior creation should succeed")

  # Step 4: Run a QSP simulation with mapped parameters
  mapped_params <- mapping_result$mapped_params

  sim_result <- tryCatch(
    run_qsp_simulation(
      drug = "tocilizumab",
      dose_mg_kg = 8,
      regimen = "Q4W",
      n_doses = 1,
      t_end = 336,  # 2 weeks for test speed
      parameters = mapped_params,
      verbose = FALSE
    ),
    error = function(e) NULL
  )

  expect_false(is.null(sim_result),
               info = "QSP simulation with mapped parameters should succeed")

  if (!is.null(sim_result) && !is.null(sim_result$results)) {
    results_df <- sim_result$results

    # Simulation should produce valid CRP trajectory
    if ("CRP" %in% names(results_df)) {
      crp_vals <- results_df$CRP
      expect_true(all(is.finite(crp_vals)),
                  info = "CRP values should be finite")
      expect_true(all(crp_vals >= 0),
                  info = "CRP values should be non-negative")

      # CRP should change from baseline (drug effect)
      crp_base <- qsp_config$parameters$CRP_base %||% 20
      crp_final <- crp_vals[length(crp_vals)]
      # Some change expected (not necessarily reduction for all parameter sets)
      expect_true(abs(crp_final - crp_base) < crp_base * 10,
                  info = "CRP should not diverge unreasonably from baseline")
    }
  }

  # Step 5: Verify parameter coherence
  # Mapped parameters should differ from baseline (MR evidence should have effect)
  baseline_params <- qsp_config$parameters
  mapped_names <- intersect(names(mapped_params), names(baseline_params))

  if (length(mapped_names) > 0) {
    n_changed <- sum(purrr::map_lgl(mapped_names, function(pn) {
      bl <- baseline_params[[pn]]
      mp <- mapped_params[[pn]]
      if (is.null(bl) || is.null(mp)) return(FALSE)
      abs(bl - mp) / (bl + 1e-12) > 0.001  # > 0.1% change
    }))

    # At least some parameters should have changed from baseline
    expect_true(n_changed >= 1,
                info = sprintf("at least one parameter should change from baseline (%d changed)",
                               n_changed))
  }
})
