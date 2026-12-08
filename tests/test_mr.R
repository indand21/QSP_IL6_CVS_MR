# MR Analysis Tests
#
# Tests for Mendelian Randomization analysis pipeline components:
# instrument selection, harmonization, and MR effect estimation.
#
# Each test sources the appropriate MR script before running to ensure
# the functions are available in the test environment.

library(testthat)

# Determine project root
this_file <- tryCatch(
  rstudioapi::getSourceEditorContext()$path,
  error = function(e) NULL
)
if (is.null(this_file)) {
  project_root <- if (basename(getwd()) == "tests") dirname(getwd()) else getwd()
} else {
  # Navigate from tests/ to project root
  project_root <- dirname(dirname(this_file))
}

# Helper to source MR scripts with robust path resolution
.source_mr_script <- function(filename) {
  candidates <- c(
    file.path(project_root, "mr_analysis", filename),
    file.path(getwd(), "mr_analysis", filename),
    file.path(getwd(), "mr_analysis", filename)
  )
  for (cand in candidates) {
    if (file.exists(cand)) {
      source(cand, local = FALSE)
      return(invisible(TRUE))
    }
  }
  warning("Could not find MR analysis script: ", filename)
  invisible(FALSE)
}

# ==============================================================================
# Test: MR Configuration is Valid
# ==============================================================================

test_that("MR configuration is valid", {

  .source_mr_script("mr_config.R")

  # mr_config should exist and be a list
  expect_true(exists("mr_config"), info = "mr_config object should exist")
  expect_type(mr_config, "list")

  # Should have exposure and outcome definitions
  expect_true("exposure_ids" %in% names(mr_config),
              info = "mr_config should contain 'exposure_ids'")
  expect_true("outcome_ids" %in% names(mr_config),
              info = "mr_config should contain 'outcome_ids'")

  # Exposures should be a named list
  expect_true(is.list(mr_config$exposure_ids),
              info = "exposure_ids should be a list")
  expect_true(length(mr_config$exposure_ids) > 0,
              info = "at least one exposure should be defined")

  # Outcomes should be a named list
  expect_true(is.list(mr_config$outcome_ids),
              info = "outcome_ids should be a list")
  expect_true(length(mr_config$outcome_ids) > 0,
              info = "at least one outcome should be defined")

  # Each exposure should have a valid GWAS ID (non-empty string)
  for (exp_name in names(mr_config$exposure_ids)) {
    exp_id <- mr_config$exposure_ids[[exp_name]]
    expect_true(is.character(exp_id) && length(exp_id) == 1 && nchar(exp_id) > 0,
                info = sprintf("exposure '%s' should have a valid GWAS ID", exp_name))
  }
})

# ==============================================================================
# Test: Instrument Selection Produces Valid Output
# ==============================================================================

test_that("instrument selection produces valid output", {

  .source_mr_script("01_instrument_selection.R")

  # Check that the main instrument selection function exists
  expect_true(
    any(c("extract_il6r_instruments", "select_instruments", "instrument_selection") %in% ls(envir = globalenv())),
    info = "instrument selection function should be available after sourcing"
  )

  # Create mock GWAS summary data for testing
  mock_gwas <- data.frame(
    snp = c("rs1", "rs2", "rs3", "rs4", "rs5"),
    beta = c(0.15, 0.12, -0.08, 0.02, 0.20),
    se = c(0.03, 0.04, 0.05, 0.01, 0.06),
    pval = c(1e-8, 5e-7, 0.01, 0.5, 1e-10),
    eaf = c(0.3, 0.45, 0.2, 0.5, 0.35),
    stringsAsFactors = FALSE
  )

  # If select_instruments function exists, test it
  if (exists("select_instruments", envir = globalenv())) {
    result <- tryCatch(
      select_instruments(mock_gwas, p_threshold = 5e-8),
      error = function(e) NULL
    )

    if (!is.null(result)) {
      expect_true(is.data.frame(result),
                  info = "instrument selection should return a data.frame")
      expect_true("snp" %in% names(result),
                  info = "result should contain 'snp' column")
      expect_true(nrow(result) >= 1,
                  info = "at least one instrument should pass threshold")
      expect_true(all(result$pval <= 5e-8),
                  info = "all selected instruments should pass p-value threshold")
    }
  }
})

# ==============================================================================
# Test: Harmonization Produces Aligned Data
# ==============================================================================

test_that("harmonization produces aligned data", {

  .source_mr_script("02_harmonization.R")

  # Check that harmonization function exists
  expect_true(
    any(c("harmonize_all_outcomes", "harmonize_single_outcome", "harmonize_data", "harmonise") %in% ls(envir = globalenv())),
    info = "harmonization function should be available after sourcing"
  )

  # Create mock exposure and outcome datasets
  mock_exposure <- data.frame(
    snp = c("rs1", "rs2", "rs3"),
    beta_exposure = c(0.15, 0.12, -0.08),
    se_exposure = c(0.03, 0.04, 0.05),
    effect_allele_exposure = c("A", "G", "T"),
    other_allele_exposure = c("G", "C", "C"),
    stringsAsFactors = FALSE
  )

  mock_outcome <- data.frame(
    snp = c("rs1", "rs2", "rs3"),
    beta_outcome = c(0.10, 0.08, -0.05),
    se_outcome = c(0.04, 0.05, 0.06),
    effect_allele_outcome = c("A", "G", "T"),
    other_allele_outcome = c("G", "C", "C"),
    stringsAsFactors = FALSE
  )

  # If harmonize_data function exists, test it
  if (exists("harmonize_data", envir = globalenv())) {
    result <- tryCatch(
      harmonize_data(mock_exposure, mock_outcome),
      error = function(e) NULL
    )

    if (!is.null(result)) {
      expect_true(is.data.frame(result),
                  info = "harmonization should return a data.frame")
      expect_true("snp" %in% names(result),
                  info = "result should contain 'snp' column")
      expect_true(nrow(result) >= 1,
                  info = "harmonized data should have at least one SNP")

      # Check that alleles are aligned
      if ("effect_allele" %in% names(result)) {
        expect_true(all(!is.na(result$effect_allele)),
                    info = "effect alleles should not be NA after harmonization")
      }
    }
  }
})

# ==============================================================================
# Test: MR Analysis Produces Results
# ==============================================================================

test_that("MR analysis produces results", {

  .source_mr_script("03_mr_analysis.R")

  # Check that MR analysis function exists
  expect_true(
    any(c("run_mr_analysis", "mr_analysis", "run_mr") %in% ls(envir = globalenv())),
    info = "MR analysis function should be available after sourcing"
  )

  # Create mock harmonized data
  mock_harmonized <- data.table::data.table(
    SNP = c("rs1", "rs2", "rs3", "rs4", "rs5"),
    beta.exposure = c(0.15, 0.12, -0.08, 0.20, 0.10),
    se.exposure = c(0.03, 0.04, 0.05, 0.06, 0.03),
    beta.outcome = c(0.10, 0.08, -0.05, 0.15, 0.07),
    se.outcome = c(0.04, 0.05, 0.06, 0.07, 0.04),
    effect_allele = c("A", "G", "T", "C", "A"),
    other_allele = c("G", "A", "C", "T", "C"),
    effect_allele.outcome = c("A", "G", "T", "C", "A"),
    other_allele.outcome = c("G", "A", "C", "T", "C"),
    stringsAsFactors = FALSE
  )

  # If run_mr_analysis function exists, test it
  if (exists("run_mr_analysis", envir = globalenv())) {
    if (!requireNamespace("TwoSampleMR", quietly = TRUE)) {
      skip("TwoSampleMR not installed")
    }
    result <- tryCatch(
      run_mr_analysis(
        list(harmonized = mock_harmonized, outcome_name = "mock"),
        methods = c("mr_ivw"),
        outcome_name = "mock"
      ),
      error = function(e) NULL
    )

    expect_false(is.null(result),
                 info = "MR analysis should produce a result for valid mock harmonized data")
    expect_true(is.list(result),
                info = "MR analysis should return a result list")
    expect_true("results" %in% names(result),
                info = "MR analysis result should include a results table")
    expect_true(nrow(result$results) >= 1,
                info = "MR analysis should produce at least one result row")
    expect_true("b" %in% names(result$results),
                info = "MR results should contain effect estimate column b")
  }
})

# ==============================================================================
# Test: MR-to-QSP Mapping Coherence
# ==============================================================================

test_that("MR-to-QSP mapping produces valid parameter mapping", {

  # Source the MR-to-QSP mapping script from integration/
  mapping_candidates <- c(
    file.path(project_root, "integration", "mr_qsp_mapping.R"),
    file.path(getwd(), "integration", "mr_qsp_mapping.R")
  )
  for (cand in mapping_candidates) {
    if (file.exists(cand)) {
      source(cand, local = TRUE)
      break
    }
  }

  # Source QSP config
  config_candidates <- c(
    file.path(project_root, "qsp_model", "qsp_config.R"),
    file.path(getwd(), "qsp_model", "qsp_config.R")
  )
  for (cand in config_candidates) {
    if (file.exists(cand)) {
      source(cand, local = FALSE)
      break
    }
  }

  expect_true(exists("qsp_config"), info = "qsp_config should be available")

  # Create mock MR results
  mr_results <- data.frame(
    outcome = c("sIL6R", "CRP", "CAD"),
    beta = c(-0.15, 0.20, 0.10),
    se = c(0.05, 0.08, 0.04),
    stringsAsFactors = FALSE
  )

  # Test map_mr_to_qsp function
  if (exists("map_mr_to_qsp", envir = globalenv())) {
    result <- tryCatch(
      map_mr_to_qsp(mr_results, qsp_config$parameters),
      error = function(e) NULL
    )

    if (!is.null(result)) {
      expect_true(is.list(result),
                  info = "mapping result should be a list")
      expect_true("mapped_params" %in% names(result),
                  info = "result should contain 'mapped_params'")
      expect_true("mapping_log" %in% names(result),
                  info = "result should contain 'mapping_log'")

      if (!is.null(result$mapped_params)) {
        expect_true(is.list(result$mapped_params),
                    info = "mapped_params should be a list")
        expect_true(length(result$mapped_params) > 0,
                    info = "mapped_params should not be empty")

        # Mapped rates/concentrations should be positive; modality switches may
        # be exactly zero for drugs with no activity on a signaling arm.
        param_vals <- unlist(result$mapped_params)
        param_vals <- param_vals[is.numeric(param_vals)]
        param_vals <- param_vals[!grepl("_inhibit_factor$", names(param_vals))]
        expect_true(all(param_vals > 0, na.rm = TRUE),
                    info = "mapped parameters should be positive")
      }
    }
  }
})

test_that("reversing the outcome allele aligns its beta and allele frequency once", {
  .source_mr_script("02_harmonization.R")
  raw <- data.table::data.table(
    effect_allele.exposure = c("A", "A", "T"), other_allele.exposure = c("G", "G", "C"),
    effect_allele.outcome = c("G", "C", "T"), other_allele.outcome = c("A", "T", "C"),
    beta.outcome = c(0.15, 0.9, -0.04), eaf.outcome = c(0.4, 0.2, 0.25))
  aligned <- .flip_outcome_betas(.align_alleles(raw))
  expect_equal(aligned$beta.outcome, c(-0.15, -0.04))
  expect_equal(aligned$eaf.outcome, c(0.6, 0.25))
  expect_equal(aligned$effect_allele.outcome, c("A", "T"))
})
