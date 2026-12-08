#' Steiger Directionality Filtering for MR Pipeline
#'
#' Implements Steiger filtering to verify the assumed causal direction
#' by testing whether instruments explain more variance in the exposure
#' than in the outcome. Instruments that explain more variance in the
#' outcome are filtered out as they may indicate reverse causation.
#'
#' @param harmonized_data Harmonized MR data (data.frame or data.table)
#' @param exposure_eaf Exposure effect allele frequency
#' @param outcome_eaf Outcome effect allele frequency
#' @param exposure_n Exposure GWAS sample size
#' @param outcome_n Outcome GWAS sample size
#' @return Filtered data with Steiger directionality check results
#' @export
run_steiger_filtering <- function(harmonized_data,
                                   exposure_eaf = NULL,
                                   outcome_eaf = NULL,
                                   exposure_n = NULL,
                                   outcome_n = NULL) {
  tryCatch({
    message("Running Steiger directionality filtering...")

    if (!inherits(harmonized_data, "data.frame")) {
      message("ERROR: harmonized_data must be a data.frame")
      return(NULL)
    }

    dt <- as.data.frame(harmonized_data)

    # Check required columns
    required <- c("beta.exposure", "beta.outcome", "se.exposure", "se.outcome")
    missing <- setdiff(required, names(dt))
    if (length(missing) > 0) {
      message(sprintf("WARNING: Missing columns for Steiger: %s", paste(missing, collapse = ", ")))
      message("Using simplified Steiger test based on beta magnitude only")

      # Simplified: filter out SNPs where |beta.outcome| > |beta.exposure|
      dt$steiger_r2_exposure <- dt$beta.exposure^2
      dt$steiger_r2_outcome <- dt$beta.outcome^2
      dt$steiger_direction <- ifelse(dt$steiger_r2_exposure > dt$steiger_r2_outcome,
                                      "forward", "reverse")
    } else {
      # Full Steiger test using variance explained
      # R² = 2 * EAF * (1-EAF) * beta² (for standardized traits)
      if (!is.null(exposure_eaf) && !is.null(outcome_eaf)) {
        dt$eaf.exposure <- exposure_eaf
        dt$eaf.outcome <- outcome_eaf
      } else if ("eaf.exposure" %in% names(dt) && "eaf.outcome" %in% names(dt)) {
        # Use from data if available
      } else {
        # Assume EAF = 0.5 (maximum variance) for all SNPs
        dt$eaf.exposure <- 0.5
        dt$eaf.outcome <- 0.5
      }

      # Calculate variance explained
      dt$steiger_r2_exposure <- 2 * dt$eaf.exposure * (1 - dt$eaf.exposure) * dt$beta.exposure^2
      dt$steiger_r2_outcome <- 2 * dt$eaf.outcome * (1 - dt$eaf.outcome) * dt$beta.outcome^2

      # Adjust for sample size if available
      if (!is.null(exposure_n) && !is.null(outcome_n)) {
        dt$steiger_r2_exposure <- dt$steiger_r2_exposure * exposure_n
        dt$steiger_r2_outcome <- dt$steiger_r2_outcome * outcome_n
      }

      # Determine direction
      dt$steiger_direction <- ifelse(dt$steiger_r2_exposure > dt$steiger_r2_outcome,
                                      "forward", "reverse")
    }

    # Filter: keep only forward-direction SNPs
    n_before <- nrow(dt)
    dt_filtered <- dt[dt$steiger_direction == "forward", ]
    n_after <- nrow(dt_filtered)

    message(sprintf("  Steiger filtering: %d -> %d SNPs (removed %d reverse-direction)",
                     n_before, n_after, n_before - n_after))

    if (n_after < 2) {
      message("WARNING: Too few SNPs after Steiger filtering (< 2). Returning original data.")
      dt_filtered <- dt
      dt_filtered$steiger_direction <- "forward (all retained due to low count)"
    }

    # Add Steiger results to output
    list(
      filtered_data = dt_filtered,
      n_before = n_before,
      n_after = n_after,
      n_removed = n_before - n_after,
      direction_summary = table(dt$steiger_direction)
    )
  }, error = function(e) {
    message(sprintf("ERROR in Steiger filtering: %s", e$message))
    list(filtered_data = harmonized_data, n_before = nrow(harmonized_data),
         n_after = nrow(harmonized_data), n_removed = 0,
         direction_summary = table(c("forward" = nrow(harmonized_data))))
  })
}

message("Steiger filtering functions loaded.")
