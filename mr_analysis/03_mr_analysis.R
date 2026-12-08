#' Mendelian Randomization Analysis
#'
#' Performs MR analysis using multiple methods (IVW, MR-Egger, weighted median, etc.)
#' across all harmonized outcomes. Supports univariable and multivariable MR,
#' forest plots, and results export.
#'
#' @section Pipeline Step:
#'   This is the third step in the MR analysis pipeline. It takes harmonized
#'   data from step 2 and estimates causal effects using multiple MR methods.
#'
#' @section Functions:
#'   - \code{run_mr_analysis()}: Run univariable MR with multiple methods
#'   - \code{run_mr_all_outcomes()}: Run MR for all harmonized outcomes
#'   - \code{run_mvmr()}: Multivariable MR analysis
#'   - \code{plot_mr_forest()}: Create forest plot of MR results
#'   - \code{export_mr_results()}: Export results to CSV
#'
#' @details
#' The MR analysis implements the following methods:
#' \describe{
#'   \item{IVW}{Inverse-variance weighted (fixed effects, default)}
#'   \item{MR-Egger}{MR-Egger regression (pleiotropy-robust, provides intercept test)}
#'   \item{Weighted Median}{Weighted median estimator (robust to invalid instruments)}
#'   \item{Simple Mode}{Simple mode estimation}
#'   \item{Weighted Mode}{Weighted mode estimation}
#' }
#'
#' @importFrom data.table fread fwrite data.table rbindlist setnames
#' @importFrom dplyr filter select mutate rename bind_rows group_by summarise
#' @importFrom ggplot2 ggplot aes geom_point geom_errorbar geom_segment labs
#'   theme_minimal theme element_text element_blank coord_flip ggsave
#' @importFrom purrr map_dfr imap safely
#' @importFrom TwoSampleMR mr mr_heterogeneity mr_pleiotropy_test
#'   mr_singlesnp mr_forest_plot
#' @importFrom MVMR mvmr_ivw
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Run MR for single outcome
#' mr_results <- run_mr_analysis(harmonized_data)
#'
#' # Run MR for all outcomes
#' all_results <- run_mr_all_outcomes(harmonized_list)
#'
#' # Create forest plot
#' plot_mr_forest(all_results)
#'
#' # Export results
#' export_mr_results(all_results, "output/mr_results.csv")
#' }

# ==============================================================================
# Load configuration
# ==============================================================================

if (!exists("mr_config")) {
  config_path <- file.path(dirname(rstudioapi::getSourceEditorContext()$path), "mr_config.R")
  if (!file.exists(config_path)) {
    config_path <- "mr_analysis/mr_config.R"
  }
  source(config_path)
}

# ==============================================================================
# Univariable MR Analysis
# ==============================================================================

#' Run MR Analysis
#'
#' Performs MR analysis using multiple methods on harmonized exposure-outcome data.
#'
#' @param harmonized_data Harmonized data from step 2. Can be either:
#'   \describe{
#'     \item{TwoSampleMR harmonised object}{As returned by harmonise_data()}
#'     \item{List with $harmonized element}{Data.table with beta.exposure, beta.outcome, etc.}
#'   }
#' @param methods Character vector of MR methods to use. Default uses all methods
#'   specified in mr_config$mr_analysis$methods.
#' @param outcome_name Optional outcome name for labeling results.
#'
#' @return A list containing:
#'   \describe{
#'     \item{results}{Data.table with MR results for all methods}
#'   \item{outcome_name}{Name of the outcome}
#'     \item{single_snp}{Single SNP analysis results (if available)}
#'     \item{heterogeneity}{Cochran's Q heterogeneity statistics}
#'     \item{pleiotropy}{MR-Egger pleiotropy test results}
#'   }
#'   The results data.table includes:
#'   \describe{
#'     \item{method}{MR method name}
#'     \item{nsnp}{Number of SNPs used}
#'     \item{b}{Causal estimate (beta)}
#'     \item{se}{Standard error}
#'     \item{ci_lower}{Lower bound of 95% CI}
#'     \item{ci_upper}{Upper bound of 95% CI}
#'     \item{pval}{P-value}
#'     \item{outcome_name}{Outcome name}
#'   }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' harmonized <- harmonize_single_outcome(instruments, "CAD")
#' mr_results <- run_mr_analysis(harmonized)
#' print(mr_results$results)
#' }
run_mr_analysis <- function(
  harmonized_data,
  methods = mr_config$mr_analysis$methods,
  outcome_name = NULL
) {

  tryCatch({
    message("Running MR analysis...")

    # ---- Prepare harmonized data ----
    harmonised_obj <- NULL

    if (inherits(harmonized_data, "two_sample_harmonised")) {
      harmonised_obj <- harmonized_data
    } else if (is.list(harmonized_data) && !is.null(harmonized_data$harmonised_object)) {
      harmonised_obj <- harmonized_data$harmonised_object
    }

    if (is.null(harmonised_obj) && !is.null(harmonized_data$harmonized)) {
      # Convert data.table to TwoSampleMR format
      harmonised_obj <- .create_harmonised_object(harmonized_data$harmonized)
    }

    if (is.null(harmonised_obj)) {
      message("ERROR: Cannot parse harmonized data format")
      return(NULL)
    }

    message(sprintf("  Running %d MR methods...", length(methods)))

    # ---- Run MR methods ----
    results_list <- list()

    for (method_name in methods) {
      method_result <- tryCatch({
        mr_result <- TwoSampleMR::mr(
          harmonised_obj,
          method_list = c(method_name)
        )
        mr_result
      }, error = function(e) {
        message(sprintf("    WARNING: %s failed - %s", method_name, e$message))
        NULL
      })

      if (!is.null(method_result) && nrow(method_result) > 0) {
        results_list[[method_name]] <- method_result
        message(sprintf("    %s: b = %.4f, p = %.2e",
                        method_name,
                        method_result$b[1],
                        method_result$pval[1]))
      }
    }

    if (length(results_list) == 0) {
      message("ERROR: All MR methods failed")
      return(NULL)
    }

    # Combine results
    combined_results <- do.call(rbind, results_list)

    # Add outcome name if provided
    if (!is.null(outcome_name)) {
      combined_results$outcome_name <- outcome_name
    }

    # Calculate 95% CI if not present
    if (!"ci_lower" %in% names(combined_results)) {
      combined_results$ci_lower <- combined_results$b - 1.96 * combined_results$se
      combined_results$ci_upper <- combined_results$b + 1.96 * combined_results$se
    }

    # ---- Single SNP analysis ----
    single_snp <- NULL
    tryCatch({
      single_snp <- TwoSampleMR::mr_singlesnp(harmonised_obj)
    }, error = function(e) {
      message(sprintf("    Single SNP analysis not available: %s", e$message))
    })

    # ---- Heterogeneity ----
    heterogeneity <- NULL
    tryCatch({
      heterogeneity <- TwoSampleMR::mr_heterogeneity(harmonised_obj)
    }, error = function(e) {
      message(sprintf("    Heterogeneity test not available: %s", e$message))
    })

    # ---- Pleiotropy test ----
    pleiotropy <- NULL
    tryCatch({
      pleiotropy <- TwoSampleMR::mr_pleiotropy_test(harmonised_obj)
    }, error = function(e) {
      message(sprintf("    Pleiotropy test not available: %s", e$message))
    })

    message(sprintf("  MR analysis complete: %d methods successful", length(results_list)))

    return(list(
      results = combined_results,
      outcome_name = outcome_name,
      single_snp = single_snp,
      heterogeneity = heterogeneity,
      pleiotropy = pleiotropy,
      harmonised_object = harmonised_obj
    ))

  }, error = function(e) {
    message(sprintf("ERROR in MR analysis: %s", e$message))
    return(NULL)
  })
}

# ==============================================================================
# MR for All Outcomes
# ==============================================================================

#' Run MR for All Outcomes
#'
#' Iterates over all harmonized outcomes and runs MR analysis for each.
#' Uses purrr::imap for clean iteration with named results.
#'
#' @param harmonized_list Named list of harmonized results from harmonize_all_outcomes().
#' @param methods Character vector of MR methods (default: all configured methods).
#' @param save_results Whether to save results to disk (default: TRUE).
#'
#' @return A named list where each element contains the MR results for that outcome,
#'   as returned by run_mr_analysis().
#'
#' @export
#'
#' @examples
#' \dontrun{
#' all_harmonized <- harmonize_all_outcomes(instruments)
#' all_mr <- run_mr_all_outcomes(all_harmonized)
#' }
run_mr_all_outcomes <- function(
  harmonized_list,
  methods = mr_config$mr_analysis$methods,
  save_results = TRUE,
  expected_outcomes = NULL
) {

  tryCatch({
    if (is.null(harmonized_list) || length(harmonized_list) == 0) {
      message("ERROR: No harmonized data provided")
      return(NULL)
    }

    message(sprintf("Running MR analysis for %d outcomes...", length(harmonized_list)))

    # Run MR for each outcome using purrr::imap
    results <- purrr::imap(harmonized_list, function(harmonized, outcome_name) {
      message(sprintf("\n--- MR Analysis: %s ---", outcome_name))

      safe_mr <- purrr::safely(run_mr_analysis)
      result <- safe_mr(
        harmonized_data = harmonized,
        methods = methods,
        outcome_name = outcome_name
      )

      if (!is.null(result$error)) {
        message(sprintf("  ERROR for %s: %s", outcome_name, result$error$message))
        return(NULL)
      }

      return(result$result)
    })

    # Remove failed outcomes
    results <- purrr::compact(results)

    successful <- length(results)
    message(sprintf("\nMR analysis complete: %d/%d outcomes successful",
                    successful, length(harmonized_list)))

    # ---- Save results ----
    if (save_results && !is.null(expected_outcomes) && !setequal(names(results), expected_outcomes)) {
      stop("Incomplete outcome set. Missing: ", paste(setdiff(expected_outcomes, names(results)), collapse = ", "))
    }
    if (save_results && successful > 0) {
      output_dir <- mr_config$paths$output
      if (!dir.exists(output_dir)) {
        dir.create(output_dir, recursive = TRUE)
      }

      # Save individual outcome results
      for (outcome_name in names(results)) {
        outcome_file <- file.path(output_dir,
                                  sprintf("mr_results_%s.rds", outcome_name))
        saveRDS(results[[outcome_name]], outcome_file)
      }

      # Save combined results table
      combined <- export_mr_results(results, save = FALSE)
      combined_file <- file.path(output_dir, "mr_results_all.csv")
      data.table::fwrite(combined, combined_file, row.names = FALSE)
      message(sprintf("  Combined results saved to %s", combined_file))
    }

    return(results)

  }, error = function(e) {
    message(sprintf("ERROR in run_mr_all_outcomes: %s", e$message))
    return(NULL)
  })
}

# ==============================================================================
# Multivariable MR
# ==============================================================================

#' Run Multivariable MR (MVMR)
#'
#' Performs multivariable MR analysis to estimate direct causal effects
#' while accounting for multiple correlated exposures.
#'
#' @param exposure_list List of exposure instruments (multiple exposures).
#' @param outcome_data Outcome harmonized data.
#' @param outcome_name Name of the outcome.
#' @param method MVMR method to use (default: "mvmr_ivw").
#'
#' @return A list containing:
#'   \describe{
#'     \item{results}{MVMR results with direct effects}
#'     \item{outcome_name}{Outcome name}
#'     \item{method}{Method used}
#'   }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # MVMR with IL6R and CRP as exposures
#' mvmr_results <- run_mvmr(
#'   exposure_list = list(il6r_instruments, crp_instruments),
#'   outcome_data = harmonized_cad,
#'   outcome_name = "CAD"
#' )
#' }
run_mvmr <- function(
  exposure_list,
  outcome_data,
  outcome_name = NULL,
  method = "mvmr_ivw"
) {

  tryCatch({
    message(sprintf("Running MVMR analysis (%s)...", method))

    if (!requireNamespace("MVMR", quietly = TRUE)) {
      message("ERROR: MVMR package not installed")
      return(NULL)
    }

    # ---- Prepare data for MVMR ----
    # MVMR requires bx (exposure effects) and bx.se (standard errors) matrix
    n_exposures <- length(exposure_list)
    message(sprintf("  %d exposures in MVMR model", n_exposures))

    # Get common SNPs across all exposures
    common_snps <- Reduce(intersect,
                          lapply(exposure_list, function(x) x$SNP))

    message(sprintf("  %d common SNPs across exposures", length(common_snps)))

    if (length(common_snps) < 2) {
      message("ERROR: Insufficient common SNPs for MVMR")
      return(NULL)
    }

    # Build bx and bx.se matrices
    bx_matrix <- matrix(NA, nrow = length(common_snps), ncol = n_exposures)
    bx_se_matrix <- matrix(NA, nrow = length(common_snps), ncol = n_exposures)

    for (i in seq_along(exposure_list)) {
      exp_data <- exposure_list[[i]]
      exp_data <- exp_data[SNP %in% common_snps]
      exp_data <- exp_data[match(common_snps, SNP)]

      bx_matrix[, i] <- exp_data$beta
      bx_se_matrix[, i] <- exp_data$se
    }

    # Get outcome effects for common SNPs
    outcome_subset <- outcome_data$harmonized[SNP %in% common_snps]
    outcome_subset <- outcome_subset[match(common_snps, outcome_subset$SNP)]

    by_vec <- outcome_subset$beta.outcome
    by_se_vec <- outcome_subset$se.outcome

    # ---- Run MVMR ----
    mvmr_result <- tryCatch({
      if (method == "mvmr_ivw") {
        MVMR::mvmr_ivw(bx = bx_matrix,
                       bxse = bx_se_matrix,
                       by = by_vec,
                       byse = by_se_vec)
      } else {
        message(sprintf("  WARNING: MVMR method '%s' not implemented, using IVW", method))
        MVMR::mvmr_ivw(bx = bx_matrix,
                       bxse = bx_se_matrix,
                       by = by_vec,
                       byse = by_se_vec)
      }
    }, error = function(e) {
      message(sprintf("  MVMR failed: %s", e$message))
      NULL
    })

    if (is.null(mvmr_result)) {
      return(NULL)
    }

    # Extract results
    results <- data.table::data.table(
      exposure = paste0("Exposure_", seq_len(n_exposures)),
      b = mvmr_result$Estimates,
      se = sqrt(diag(mvmr_result$Variance)),
      pval = 2 * pnorm(-abs(mvmr_result$Estimates / sqrt(diag(mvmr_result$Variance)))),
      outcome_name = outcome_name,
      method = method
    )

    results[, ci_lower := b - 1.96 * se]
    results[, ci_upper := b + 1.96 * se]

    message(sprintf("  MVMR complete: %d direct effects estimated", nrow(results)))

    return(list(
      results = results,
      outcome_name = outcome_name,
      method = method,
      mvmr_object = mvmr_result
    ))

  }, error = function(e) {
    message(sprintf("ERROR in MVMR analysis: %s", e$message))
    return(NULL)
  })
}

# ==============================================================================
# Forest Plot
# ==============================================================================

#' Plot MR Forest Plot
#'
#' Creates a forest plot showing MR causal estimates across multiple outcomes
#' and/or methods.
#'
#' @param mr_results MR results from run_mr_all_outcomes() or run_mr_analysis().
#' @param method Character vector of methods to include in plot.
#'   If NULL, uses IVW results only.
#' @param primary_method Primary method to highlight (default: "mr_ivw").
#' @param save_plot Whether to save the plot (default: TRUE).
#' @param plot_dir Directory to save the plot.
#'
#' @return A ggplot forest plot object.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' all_mr <- run_mr_all_outcomes(harmonized_list)
#' plot_mr_forest(all_mr)
#' }
plot_mr_forest <- function(
  mr_results,
  method = NULL,
  primary_method = "mr_ivw",
  save_plot = mr_config$output$save_plots,
  plot_dir = mr_config$paths$figures
) {

  tryCatch({
    if (is.null(mr_results)) {
      message("ERROR: No MR results provided")
      return(NULL)
    }

    # Extract results
    if (is.list(mr_results) && !"b" %in% names(mr_results)) {
      # List of outcome results
      results_list <- purrr::map(mr_results, ~ .x$results)
      combined <- data.table::rbindlist(results_list, fill = TRUE)
    } else {
      # Single results table
      combined <- data.table::as.data.table(mr_results)
    }

    # Filter by method if specified
    if (!is.null(method)) {
      combined <- combined[method %in% method]
    }

    if (nrow(combined) == 0) {
      message("WARNING: No results to plot after filtering")
      return(NULL)
    }

    # Create outcome_method label
    if (!"outcome_name" %in% names(combined)) {
      combined$outcome_name <- "Outcome"
    }

    combined[, label := paste0(outcome_name, " (", method, ")")]
    combined[, is_primary := method == primary_method]

    # Order by outcome and method
    combined <- combined[order(outcome_name, method)]
    combined[, label := factor(label, levels = label)]

    # Create forest plot
    p <- ggplot2::ggplot(combined, ggplot2::aes(x = b, y = label)) +
      ggplot2::geom_point(
        ggplot2::aes(color = is_primary),
        size = 3,
        show.legend = FALSE
      ) +
      ggplot2::geom_errorbar(
        ggplot2::aes(xmin = ci_lower, xmax = ci_upper),
        width = 0.2
      ) +
      ggplot2::geom_vline(xintercept = 0, linetype = "dashed", color = "gray50") +
      ggplot2::scale_color_manual(values = c("TRUE" = "red", "FALSE" = "black")) +
      ggplot2::labs(
        title = "MR Forest Plot",
        subtitle = sprintf("%d outcome-method combinations", nrow(combined)),
        x = "Causal Estimate (Beta)",
        y = NULL,
        color = "Primary Method"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        axis.text.y = ggplot2::element_text(size = 9),
        panel.grid.minor = ggplot2::element_blank()
      ) +
      ggplot2::coord_flip()

    # Save plot
    if (save_plot && !is.null(plot_dir)) {
      if (!dir.exists(plot_dir)) {
        dir.create(plot_dir, recursive = TRUE)
      }

      plot_format <- mr_config$output$plot_format
      plot_dpi <- mr_config$output$plot_dpi
      n_outcomes <- length(unique(combined$outcome_name))
      plot_height <- max(4, n_outcomes * 0.6)

      ggplot2::ggsave(
        filename = file.path(plot_dir, sprintf("mr_forest.%s", plot_format)),
        plot = p,
        width = mr_config$output$plot_width,
        height = plot_height,
        dpi = plot_dpi
      )

      message(sprintf("  Forest plot saved to %s", plot_dir))
    }

    if (interactive()) {
      print(p)
    }

    return(p)

  }, error = function(e) {
    message(sprintf("ERROR in forest plot: %s", e$message))
    return(NULL)
  })
}

# ==============================================================================
# Export Results
# ==============================================================================

#' Export MR Results
#'
#' Exports MR results to CSV file for downstream analysis and reporting.
#'
#' @param mr_results MR results from run_mr_all_outcomes() or run_mr_analysis().
#' @param output_path File path for exported CSV. If NULL, uses default path
#'   from mr_config$paths$output.
#' @param save Whether to save to disk (default: TRUE).
#'
#' @return A data.table with exported results.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' all_mr <- run_mr_all_outcomes(harmonized_list)
#' export_mr_results(all_mr, "output/mr_results.csv")
#' }
export_mr_results <- function(
  mr_results,
  output_path = NULL,
  save = TRUE
) {

  tryCatch({
    if (is.null(mr_results)) {
      message("ERROR: No MR results to export")
      return(NULL)
    }

    # Extract results table
    if (is.list(mr_results) && !"b" %in% names(mr_results)) {
      results_list <- purrr::map(mr_results, ~ .x$results)
      combined <- data.table::rbindlist(results_list, fill = TRUE)
    } else {
      combined <- data.table::as.data.table(mr_results)
    }

    if (nrow(combined) == 0) {
      message("WARNING: No results to export")
      return(NULL)
    }

    # Standardize column names
    export_cols <- c("outcome_name", "method", "nsnp", "b", "se",
                     "ci_lower", "ci_upper", "pval")
    available_cols <- intersect(export_cols, names(combined))
    exported <- combined[, ..available_cols]

    # Add significance flag
    exported[, significant := pval < 0.05]
    exported[, direction := ifelse(b > 0, "positive", "negative")]

    # Save to file
    if (save) {
      if (is.null(output_path)) {
        output_path <- file.path(mr_config$paths$output, "mr_results.csv")
      }

      # Ensure output directory exists
      output_dir <- dirname(output_path)
      if (!dir.exists(output_dir)) {
        dir.create(output_dir, recursive = TRUE)
      }

      data.table::fwrite(exported, output_path, row.names = FALSE)
      message(sprintf("  MR results exported to %s", output_path))
      message(sprintf("  %d rows exported", nrow(exported)))
    }

    return(exported)

  }, error = function(e) {
    message(sprintf("ERROR exporting MR results: %s", e$message))
    return(NULL)
  })
}

# ==============================================================================
# Internal Helper Functions
# ==============================================================================

#' Create Harmonised Object
#'
#' Converts a harmonized data.table to a TwoSampleMR harmonised object.
#'
#' @param harmonized_dt Data.table with harmonized data.
#' @return A TwoSampleMR harmonised object.
#' @keywords internal
.create_harmonised_object <- function(harmonized_dt) {

  tryCatch({
    if (!requireNamespace("TwoSampleMR", quietly = TRUE)) {
      message("WARNING: TwoSampleMR not available, cannot create harmonised object")
      return(NULL)
    }

    # Filter to non-ambiguous SNPs
    if ("ambiguous" %in% names(harmonized_dt)) {
      sub <- harmonized_dt[ambiguous == FALSE | is.na(ambiguous)]
    } else {
      sub <- harmonized_dt
    }

    # TwoSampleMR::harmonise_data expects TWO SEPARATE data frames
    outcome_name_val <- if ("outcome_name" %in% names(sub)) sub$outcome_name[1] else "outcome"

    exposure_df <- data.frame(
      SNP = tolower(sub$SNP),
      id.exposure = if ("id.exposure" %in% names(sub)) sub$id.exposure else "IL6R",
      exposure = "IL6R",
      beta.exposure = sub$beta.exposure,
      se.exposure = sub$se.exposure,
      effect_allele.exposure = toupper(sub$effect_allele),
      other_allele.exposure = toupper(sub$other_allele),
      stringsAsFactors = FALSE
    )
    exposure_df$eaf.exposure <- if ("eaf.exposure" %in% names(sub)) sub$eaf.exposure else NA_real_
    if ("pval.exposure" %in% names(sub)) exposure_df$pval.exposure <- sub$pval.exposure

    outcome_df <- data.frame(
      SNP = tolower(sub$SNP),
      id.outcome = if ("id.outcome" %in% names(sub)) sub$id.outcome else outcome_name_val,
      outcome = outcome_name_val,
      beta.outcome = sub$beta.outcome,
      se.outcome = sub$se.outcome,
      effect_allele.outcome = toupper(sub$effect_allele.outcome),
      other_allele.outcome = toupper(sub$other_allele.outcome),
      stringsAsFactors = FALSE
    )
    outcome_df$eaf.outcome <- if ("eaf.outcome" %in% names(sub)) sub$eaf.outcome else NA_real_
    if ("pval.outcome" %in% names(sub)) outcome_df$pval.outcome <- sub$pval.outcome
    if ("N.outcome" %in% names(sub)) outcome_df$samplesize.outcome <- sub$N.outcome

    harmonised_obj <- TwoSampleMR::harmonise_data(
      exposure_dat = exposure_df,
      outcome_dat = outcome_df
    )

    return(harmonised_obj)

  }, error = function(e) {
    message(sprintf("ERROR creating harmonised object: %s", e$message))
    return(NULL)
  })
}
