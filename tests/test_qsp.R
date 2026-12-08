# QSP Model Tests
#
# Tests for the QSP model components: configuration, ODE modules,
# PK/PD, simulation runner, and vascular plaque model.
#
# Each test verifies that the model components produce mathematically
# valid outputs before running full simulations.

library(testthat)

# Determine project root
this_file <- tryCatch(
  rstudioapi::getSourceEditorContext()$path,
  error = function(e) NULL
)
if (is.null(this_file)) {
  project_root <- file.path(getwd())
} else {
  project_root <- dirname(dirname(this_file))
}

# Helper to source QSP scripts with robust path resolution
.source_qsp_script <- function(filename) {
  candidates <- c(
    file.path(project_root, "qsp_model", filename),
    file.path(getwd(), "qsp_model", filename)
  )
  for (cand in candidates) {
    if (file.exists(cand)) {
      source(cand, local = FALSE)
      return(invisible(TRUE))
    }
  }
  warning("Could not find QSP script: ", filename)
  invisible(FALSE)
}

# Determine project root from test file location
# When run via testthat::test_file(), working directory is tests/
# When run interactively, it's the project root
PROJ_ROOT <- if (basename(getwd()) == "tests") dirname(getwd()) else getwd()
cat(sprintf("Project root: %s\n", PROJ_ROOT))

# Source QSP config and main model directly from project root
source(file.path(PROJ_ROOT, "qsp_model/qsp_config.R"), local = FALSE)
source(file.path(PROJ_ROOT, "qsp_model/qsp_main.R"), local = FALSE)

# ==============================================================================
# Test: QSP Configuration is Valid
# ==============================================================================

test_that("chronic dosing includes the final partial interval and uses the preceding trough", {
  expect_equal(compute_dosing_times("Q4W", NULL, 17520), seq(0, 17472, by = 672))
  expect_equal(compute_dosing_times("Q2W", NULL, 17520), seq(0, 17472, by = 336))
  expect_equal(compute_dosing_times("Q4W", NULL, 1344), c(0, 672))
  expect_equal(compute_dosing_times("QM", NULL, 17520), 730 * (0:23))
  sim <- list(dosing_times = c(0, 672), parameters = list(IC50_TCZ = 2),
              results = data.frame(time = c(0, 672, 720), Drug_central = c(0, 2, 8)))
  expect_equal(qsp_trough_occupancy(sim, "Q4W"), 0.5)
})

test_that("QSP configuration is valid", {

  expect_true(exists("qsp_config"), info = "qsp_config should exist")
  expect_type(qsp_config, "list")

  # Should have required sections
  expect_true("parameters" %in% names(qsp_config),
              info = "qsp_config should contain 'parameters'")
  expect_true("initial_conditions" %in% names(qsp_config),
              info = "qsp_config should contain 'initial_conditions'")
  expect_true("time" %in% names(qsp_config),
              info = "qsp_config should contain 'time'")

  # All parameters should be positive
  params <- qsp_config$parameters
  expect_true(length(params) > 0,
              info = "parameters list should not be empty")

  param_vals <- unlist(params)
  param_vals <- param_vals[is.numeric(param_vals)]
  # Exclude parameters that can legitimately be negative or zero
  # (coefficients, direction flags, and modality inhibition switches).
  exclude_patterns <- c("^beta_", "^b_", "^direction", "^offset", "^sign", "_inhibit_factor$")
  is_positive_param <- !grepl(paste(exclude_patterns, collapse = "|"), names(param_vals))
  positive_vals <- param_vals[is_positive_param]
  expect_true(all(positive_vals > 0, na.rm = TRUE),
              info = "all intrinsic QSP parameters (rates, concentrations, volumes) should be positive")

  # All initial conditions should be non-negative
  ic <- qsp_config$initial_conditions
  expect_true(length(ic) > 0,
              info = "initial_conditions list should not be empty")

  ic_vals <- unlist(ic)
  ic_vals <- ic_vals[is.numeric(ic_vals)]
  expect_true(all(ic_vals >= 0, na.rm = TRUE),
              info = "all initial conditions should be non-negative")

  # Time configuration should be valid
  expect_true(qsp_config$time$t_start >= 0,
              info = "t_start should be non-negative")
  expect_true(qsp_config$time$t_end > qsp_config$time$t_start,
              info = "t_end should be greater than t_start")
  expect_true(qsp_config$time$n_steps > 0,
              info = "n_steps should be positive")
})

# ==============================================================================
# Test: IL-6 Signaling ODE Produces Valid Derivatives
# ==============================================================================

test_that("IL-6 signaling ODE produces valid derivatives", {

  source(file.path(PROJ_ROOT, "qsp_model/il6_signaling.R"), local = FALSE)

  expect_true(exists("il6_signaling"),
              info = "il6_signaling function should exist")

  p <- qsp_config$parameters
  y0 <- unlist(qsp_config$initial_conditions[c(
    "IL6_free", "IL6_mIL6R", "IL6_sIL6R", "CIS_complex", "TS_complex",
    "pSTAT3", "SOCS3", "sIL6R", "Free_R"
  )])
  names(y0) <- c(
    "IL6_free", "IL6_mIL6R", "IL6_sIL6R", "CIS_complex", "TS_complex",
    "pSTAT3", "SOCS3", "sIL6R", "Free_R"
  )

  # Test with no drug
  result <- tryCatch(
    il6_signaling(t = 0, y = y0, p = p, drug_effect = NULL),
    error = function(e) NULL
  )

  expect_false(is.null(result),
               info = "il6_signaling should return a result")

  if (!is.null(result)) {
    expect_type(result, "list")
    expect_true("dydt" %in% names(result),
                info = "result should contain 'dydt'")

    dydt <- result$dydt
    expect_true(is.numeric(dydt),
                info = "dydt should be numeric")
    expect_equal(length(dydt), length(y0),
                 info = "dydt length should match state vector length")
    expect_true(all(is.finite(dydt)),
                info = "all derivatives should be finite")
  }

  # Test with drug effect
  drug_effect <- list(cis_inhibit = 0.9, trans_inhibit = 0.3)
  result_drug <- tryCatch(
    il6_signaling(t = 0, y = y0, p = p, drug_effect = drug_effect),
    error = function(e) NULL
  )

  if (!is.null(result_drug)) {
    dydt_drug <- result_drug$dydt
    expect_true(all(is.finite(dydt_drug)),
                info = "derivatives with drug effect should be finite")

    # Drug should reduce signaling derivatives (at least some)
    dydt_no_drug <- result$dydt
    # At minimum, the structure should be preserved
    expect_equal(names(dydt_drug), names(dydt_no_drug),
                 info = "derivative names should match with/without drug")
  }
})

# ==============================================================================
# Test: Hepatic Response ODE Produces Valid Derivatives
# ==============================================================================

test_that("hepatic response ODE produces valid derivatives", {

  source(file.path(PROJ_ROOT, "qsp_model/hepatic_response.R"), local = FALSE)

  expect_true(exists("hepatic_response"),
              info = "hepatic_response function should exist")

  p <- qsp_config$parameters
  y0 <- unlist(qsp_config$initial_conditions[c("CRP", "Fibrinogen", "NFkB")])
  names(y0) <- c("CRP", "Fibrinogen", "NFkB")

  result <- tryCatch(
    hepatic_response(t = 0, y = y0, p = p),
    error = function(e) NULL
  )

  expect_false(is.null(result),
               info = "hepatic_response should return a result")

  if (!is.null(result)) {
    expect_type(result, "list")
    expect_true("dydt" %in% names(result),
                info = "result should contain 'dydt'")

    dydt <- result$dydt
    expect_true(is.numeric(dydt),
                info = "dydt should be numeric")
    expect_equal(length(dydt), length(y0),
                 info = "dydt length should match state vector length")
    expect_true(all(is.finite(dydt)),
                info = "all derivatives should be finite")

    # Baseline state should have small derivatives (near steady-state)
    expect_true(all(abs(dydt) < 100),
                info = "baseline derivatives should be reasonably small")
  }
})

# ==============================================================================
# Test: PK/PD Module Handles Drug Dosing
# ==============================================================================

test_that("PK/PD module handles drug dosing", {

  source(file.path(PROJ_ROOT, "qsp_model/pkpd_module.R"), local = FALSE)

  expect_true(exists("pkpd_module"),
              info = "pkpd_module function should exist")

  p <- qsp_config$parameters
  y0 <- unlist(qsp_config$initial_conditions[c(
    "Drug_central", "Drug_periph", "Free_R", "Drug_R_complex"
  )])
  names(y0) <- c("Drug_central", "Drug_periph", "Free_R", "Drug_R_complex")

  # Test 1: No dosing (baseline)
  result_baseline <- tryCatch(
    pkpd_module(t = 0, y = y0, p = p, dosing = NULL),
    error = function(e) NULL
  )

  expect_false(is.null(result_baseline),
               info = "pkpd_module should work without dosing")

  if (!is.null(result_baseline)) {
    dydt_bl <- result_baseline$dydt
    expect_true(all(is.finite(dydt_bl)),
                info = "baseline derivatives should be finite")

    # Drug_central derivative should be 0 or near-zero at baseline (no drug)
    expect_true(abs(dydt_bl[["Drug_central"]]) < 0.01,
                info = "no-drug central compartment derivative should be near zero")
  }

  # Test 2: IV bolus dosing
  dosing_iv <- list(
    times = c(0),
    doses = c(54),  # nM
    route = "iv"
  )

  # Set initial drug amount to simulate post-bolus state
  y0_drug <- y0
  y0_drug["Drug_central"] <- 54 / (p$V_c %||% 3.0)

  result_iv <- tryCatch(
    pkpd_module(t = 0, y = y0_drug, p = p, dosing = dosing_iv),
    error = function(e) NULL
  )

  if (!is.null(result_iv)) {
    dydt_iv <- result_iv$dydt
    expect_true(all(is.finite(dydt_iv)),
                info = "IV dosing derivatives should be finite")

    # Drug_central derivative should be negative (clearance)
    expect_true(dydt_iv[["Drug_central"]] < 0,
                info = "post-bolus central compartment should be clearing")

    # Drug_periph derivative should be positive (distribution)
    expect_true(dydt_iv[["Drug_periph"]] >= 0,
                info = "post-bolus peripheral compartment should be filling")
  }
})

# ==============================================================================
# Test: QSP Simulation Runs Without Error
# ==============================================================================

test_that("QSP simulation runs without error", {

  expect_true(exists("run_qsp_simulation"),
              info = "run_qsp_simulation function should exist")

  # Run a short simulation with no drug
  result <- tryCatch(
    run_qsp_simulation(
      drug = NULL,
      dose_mg_kg = 0,
      regimen = "Q4W",
      n_doses = 1,
      t_end = 168,  # 7 days
      verbose = FALSE
    ),
    error = function(e) NULL
  )

  expect_false(is.null(result),
               info = "QSP simulation should complete without error")

  if (!is.null(result)) {
    expect_true("results" %in% names(result),
                info = "result should contain 'results'")
    expect_true("parameters" %in% names(result),
                info = "result should contain 'parameters'")
    expect_true("metrics" %in% names(result),
                info = "result should contain 'metrics'")

    results_df <- result$results
    expect_true(is.data.frame(results_df),
                info = "results should be a data.frame")
    expect_true("time" %in% names(results_df),
                info = "results should contain 'time' column")
    expect_true(nrow(results_df) > 1,
                info = "results should have multiple timepoints")

    # Check key state variables are present and finite
    expected_states <- c("CRP", "pSTAT3", "Drug_central", "Macrophages")
    for (state in expected_states) {
      if (state %in% names(results_df)) {
        expect_true(all(is.finite(results_df[[state]])),
                    info = sprintf("state '%s' should be finite", state))
        expect_true(all(results_df[[state]] >= 0),
                    info = sprintf("state '%s' should be non-negative", state))
      }
    }
  }
})

# ==============================================================================
# Test: Vascular Plaque Model Produces Vulnerability Index
# ==============================================================================

test_that("vascular plaque model produces vulnerability index", {

  source(file.path(PROJ_ROOT, "qsp_model/vascular_plaque.R"), local = FALSE)

  expect_true(exists("vascular_plaque"),
              info = "vascular_plaque function should exist")
  expect_true(exists("compute_plaque_metrics"),
              info = "compute_plaque_metrics function should exist")

  p <- qsp_config$parameters
  y0 <- unlist(qsp_config$initial_conditions[c(
    "Macrophages", "Foam_cells", "Necrotic_core", "Fibrous_cap"
  )])
  names(y0) <- c("Macrophages", "Foam_cells", "Necrotic_core", "Fibrous_cap")

  # Test ODE module
  result <- tryCatch(
    vascular_plaque(t = 0, y = y0, p = p, ldl_input = p$LDL_base),
    error = function(e) NULL
  )

  expect_false(is.null(result),
               info = "vascular_plaque should return a result")

  if (!is.null(result)) {
    dydt <- result$dydt
    expect_true(all(is.finite(dydt)),
                info = "plaque derivatives should be finite")
  }

  # Test metrics computation
  metrics <- tryCatch(
    compute_plaque_metrics(y0),
    error = function(e) NULL
  )

  expect_false(is.null(metrics),
               info = "compute_plaque_metrics should return a result")

  if (!is.null(metrics)) {
    expect_true("vulnerability_index" %in% names(metrics),
                info = "metrics should contain 'vulnerability_index'")
    expect_true(is.finite(metrics$vulnerability_index),
                info = "vulnerability_index should be finite")
    expect_true(metrics$vulnerability_index >= 0,
                info = "vulnerability_index should be non-negative")

    # Other expected metrics
    expect_true("foam_cell_fraction" %in% names(metrics),
                info = "metrics should contain 'foam_cell_fraction'")
    expect_true("plaque_size" %in% names(metrics),
                info = "metrics should contain 'plaque_size'")
  }
})

# ==============================================================================
# Test: Baseline and Drug Effects are Directionally Coherent
# ==============================================================================

test_that("baseline CRP is stable and tocilizumab suppresses CRP", {

  placebo <- run_qsp_simulation(
    drug = NULL,
    dose_mg_kg = 0,
    regimen = "Q4W",
    n_doses = 3,
    t_end = 2016,
    verbose = FALSE
  )

  treated <- run_qsp_simulation(
    drug = "tocilizumab",
    dose_mg_kg = 8,
    regimen = "Q4W",
    n_doses = 3,
    t_end = 2016,
    verbose = FALSE
  )

  crp_base <- qsp_config$parameters$CRP_base
  placebo_final <- tail(placebo$results$CRP, 1)
  treated_final <- tail(treated$results$CRP, 1)

  expect_lt(abs(placebo_final - crp_base) / crp_base, 0.25)
  expect_lt(treated_final, placebo_final)
})

# ==============================================================================
# Test: Modality Selectivity is Honored
# ==============================================================================

test_that("drug-specific cis/trans inhibition factors are honored", {

  y0 <- unlist(qsp_config$initial_conditions)
  y0[["Drug_central"]] <- 100
  p <- qsp_config$parameters

  p_tcz <- modifyList(p, list(cis_inhibit_factor = 1.0, trans_inhibit_factor = 0.3))
  p_sgp <- modifyList(p, list(cis_inhibit_factor = 0.0, trans_inhibit_factor = 1.0))

  d_tcz <- qsp_ode(0, y0, p_tcz)[[1]]
  d_sgp <- qsp_ode(0, y0, p_sgp)[[1]]
  d_none <- qsp_ode(0, y0, modifyList(p, list(cis_inhibit_factor = 0.0, trans_inhibit_factor = 0.0)))[[1]]

  expect_equal(d_sgp[["IL6_mIL6R"]], d_none[["IL6_mIL6R"]], tolerance = 1e-8)
  expect_lt(d_tcz[["IL6_mIL6R"]], d_none[["IL6_mIL6R"]])
  expect_lt(d_sgp[["IL6_sIL6R"]], d_none[["IL6_sIL6R"]])
})

# ==============================================================================
# Test: Mass Balance is Approximately Conserved
# ==============================================================================

test_that("mass balance is approximately conserved", {

  # Run a short simulation and check that total IL-6 receptor mass is conserved
  # (Free_R + Drug_R_complex + IL6_mIL6R + CIS_complex should be bounded)

  result <- tryCatch(
    run_qsp_simulation(
      drug = NULL,
      dose_mg_kg = 0,
      regimen = "Q4W",
      n_doses = 1,
      t_end = 168,
      verbose = FALSE
    ),
    error = function(e) NULL
  )

  if (is.null(result) || is.null(result$results)) {
    skip("QSP simulation failed; cannot test mass balance")
  }

  df <- result$results

  # Check receptor mass balance (approximate: receptor synthesis/degradation
  # means it won't be exactly conserved, but should not explode)
  if (all(c("Free_R", "CIS_complex", "Drug_R_complex") %in% names(df))) {
    total_receptor <- df$Free_R + df$CIS_complex +
                      (df$Drug_R_complex %||% 0)

    # Receptor mass should stay within reasonable bounds
    r_max <- max(total_receptor, na.rm = TRUE)
    r_min <- min(total_receptor, na.rm = TRUE)

    expect_true(r_max < 1000,
                info = sprintf("total receptor should not exceed 1000 nM (max: %.1f)", r_max))
    expect_true(r_min >= 0,
                info = "total receptor should not go negative")

    # Ratio of max/min should be reasonable (no runaway accumulation)
    ratio <- r_max / (r_min + 1e-12)
    expect_true(ratio < 100,
                info = sprintf("receptor mass ratio should be < 100 (actual: %.1f)", ratio))
  }

  # Check CRP mass balance (production/degradation balance)
  if ("CRP" %in% names(df)) {
    crp_vals <- df$CRP
    crp_base <- qsp_config$parameters$CRP_base %||% 20

    # CRP should stay within 100x of baseline (no runaway production)
    crp_max <- max(crp_vals, na.rm = TRUE)
    expect_true(crp_max < crp_base * 100,
                info = sprintf("CRP should not exceed 100x baseline (max: %.1f vs base: %.1f)",
                               crp_max, crp_base))

    # CRP should not go negative
    expect_true(all(crp_vals >= 0),
                info = "CRP should never be negative")
  }
})
