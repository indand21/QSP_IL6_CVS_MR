#' Exposure/Outcome Harmonization for MR Analysis
#'
#' Harmonizes exposure and outcome GWAS summary statistics by aligning effect
#' alleles, handling palindromic SNPs, and ensuring consistent effect directions.
#' Supports single and multiple outcome harmonization using purrr::imap.
#'
#' @section Pipeline Step:
#'   This is the second step in the MR analysis pipeline. It takes the selected
#'   instruments from step 1 and aligns them with outcome GWAS data.
#'
#' @section Functions:
#'   - \code{harmonize_single_outcome()}: Harmonize exposure with a single outcome
#'   - \code{harmonize_all_outcomes()}: Harmonize exposure with all outcomes using purrr::imap
#'   - \code{plot_harmonization_summary()}: Create summary plots of harmonization
#'
#' @details
#' The harmonization process:
#' \enumerate{
#'   \item Extract outcome data for overlapping SNPs
#'   \item Align effect alleles between exposure and outcome
#'   \item Handle palindromic SNPs using EAF-based strand inference
#'   \item Remove ambiguous SNPs that cannot be reliably aligned
#'   \item Calculate harmonization statistics
#' }
#'
#' @importFrom data.table fread fwrite data.table setkey setorder merge.data.table
#' @importFrom dplyr filter select mutate rename left_join inner_join anti_join
#'   n group_by ungroup pull bind_rows
#' @importFrom ggplot2 ggplot aes geom_bar geom_col geom_text labs theme_minimal
#'   theme element_text element_blank coord_flip facet_wrap ggsave
#' @importFrom purrr imap map_dfr safely
#' @importFrom stringr str_to_upper str_detect
#' @importFrom TwoSampleMR harmonise_data
#'
#' @export
#'
#' @examples
#' \dontrun{
#' # Load instruments
#' instruments <- readRDS("data/processed/instruments/il6r_instruments.rds")
#'
#' # Harmonize with single outcome
#' harmonized <- harmonize_single_outcome(instruments, "CAD")
#'
#' # Harmonize with all outcomes
#' all_harmonized <- harmonize_all_outcomes(instruments)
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
# Single Outcome Harmonization
# ==============================================================================

#' Harmonize Exposure with a Single Outcome
#'
#' Aligns effect alleles between exposure (IL6R) and outcome GWAS data,
#' handles palindromic SNPs, and ensures consistent effect direction.
#'
#' @param exposure_instruments Data.table of exposure instruments from step 1.
#' @param outcome_name Name of the outcome (key in mr_config$outcome_ids).
#' @param outcome_data Optional pre-loaded outcome GWAS data. If NULL, will
#'   attempt to extract from IEU OpenGWAS using outcome_ids.
#' @param action_on_palindromic How to handle palindromic SNPs:
#'   \describe{
#'     \item{"guess"}{Use EAF to infer strand (default)}
#'     \item{"remove"}{Remove all palindromic SNPs}
#'     \item{"keep"}{Keep palindromic SNPs without adjustment}
#'   }
#' @param maf_threshold MAF threshold for palindromic SNP removal.
#' @param min_snps Minimum number of SNPs required after harmonization.
#'
#' @return A list containing:
#'   \describe{
#'     \item{harmonized}{Harmonized data.table with aligned alleles}
#'     \item{outcome_name}{Name of the outcome}
#'     \item{stats}{Harmonization statistics (n_snps, n_palindromic, etc.)}
#'     \item{harmonized_objects}{TwoSampleMR harmonised object (if available)}
#'   }
#'   The harmonized data.table includes columns:
#'   \describe{
#'     \item{SNP}{rsID}
#'     \item{beta.exposure}{Effect size for exposure}
#'     \item{beta.outcome}{Effect size for outcome}
#'     \item{se.exposure}{Standard error for exposure}
#'     \item{se.outcome}{Standard error for outcome}
#'     \item{effect_allele}{Aligned effect allele}
#'     \item{other_allele}{Aligned other allele}
#'     \item{eaf.exposure}{Effect allele frequency (exposure)}
#'     \item{eaf.outcome}{Effect allele frequency (outcome)}
#'     \item{palindromic}{Logical: is SNP palindromic}
#'     \item{ambiguous}{Logical: was SNP removed as ambiguous}
#'   }
#'
#' @export
#'
#' @examples
#' \dontrun{
#' instruments <- extract_il6r_instruments()
#' harmonized <- harmonize_single_outcome(instruments, "CAD")
#' print(harmonized$stats)
#' }
harmonize_single_outcome <- function(
  exposure_instruments,
  outcome_name,
  outcome_data = NULL,
  action_on_palindromic = mr_config$harmonization$action_on_palindromic,
  maf_threshold = mr_config$harmonization$maf_threshold,
  min_snps = mr_config$harmonization$min_overlap_snps,
  allow_placeholder = FALSE
) {

  tryCatch({
    message(sprintf("Harmonizing IL6R with outcome: %s", outcome_name))

    # ---- Validate inputs ----
    if (is.null(exposure_instruments) || nrow(exposure_instruments) == 0) {
      message("ERROR: No exposure instruments provided")
      return(NULL)
    }

    # ---- Load outcome data ----
    if (is.null(outcome_data)) {
      outcome_id <- mr_config$outcome_ids[[outcome_name]]
      if (is.null(outcome_id)) {
        message(sprintf("ERROR: No outcome ID found for '%s'", outcome_name))
        return(NULL)
      }

      message(sprintf("  Extracting outcome data for %s (ID: %s)...", outcome_name, outcome_id))

      # Query the IEU OpenGWAS API for outcome data
      outcome_data <- tryCatch({
        TwoSampleMR::extract_outcome_data(
          outcomes = outcome_id,
          snps = exposure_instruments$SNP
        )
      }, error = function(e) {
        message(sprintf("  API query failed: %s", e$message))
        NULL
      })

      if (is.null(outcome_data) || nrow(outcome_data) == 0) {
        if (allow_placeholder) {
          message("  WARNING: No outcome data from API. Using placeholder data for testing.")
          outcome_data <- .generate_placeholder_outcome(
            exposure_instruments,
            outcome_name = outcome_name
          )
        } else {
          message("  ERROR: No outcome data from API and placeholder fallback is disabled.")
          message("  Set allow_placeholder = TRUE to use synthetic data.")
          return(NULL)
        }
      }
    }

    if (!data.table::is.data.table(outcome_data)) {
      outcome_data <- data.table::as.data.table(outcome_data)
    }

    message(sprintf("  Outcome data loaded: %d variants", nrow(outcome_data)))

    # ---- Merge exposure and outcome by SNP ----
    # Standardize column names
    exposure_dt <- data.table::copy(exposure_instruments)
    data.table::setnames(exposure_dt,
             old = c("beta", "se", "eaf"),
             new = c("beta.exposure", "se.exposure", "eaf.exposure"),
             skip_absent = TRUE)

    outcome_dt <- data.table::copy(outcome_data)
    data.table::setnames(outcome_dt,
             old = c("beta", "se", "eaf"),
             new = c("beta.outcome", "se.outcome", "eaf.outcome"),
             skip_absent = TRUE)

    # Use explicit allele columns for both API responses and supplied raw records.
    for (col in c("effect_allele", "other_allele")) {
      if (col %in% names(exposure_dt)) data.table::setnames(exposure_dt, col, paste0(col, ".exposure"))
      if (col %in% names(outcome_dt)) data.table::setnames(outcome_dt, col, paste0(col, ".outcome"))
    }

    # Inner join on SNP
    merged <- merge(
      exposure_dt,
      outcome_dt,
      by = "SNP",
      suffixes = c(".exposure", ".outcome")
    )

    message(sprintf("  %d overlapping SNPs found", nrow(merged)))

    if (nrow(merged) < min_snps) {
      message(sprintf("WARNING: Only %d SNPs overlap (minimum: %d)", nrow(merged), min_snps))
      return(NULL)
    }

    # After merge, columns are suffixed: effect_allele.exposure, effect_allele.outcome, etc.
    # Create unified effect_allele/other_allele from exposure for helper functions
    if (!"effect_allele" %in% names(merged)) {
      merged[, effect_allele := effect_allele.exposure]
      merged[, other_allele := other_allele.exposure]
    }

    # ---- Identify palindromic SNPs ----
    # Palindromic SNPs: A/T or G/C (strand ambiguous without EAF)
    merged <- .identify_palindromic_snps(merged)

    n_palindromic <- sum(merged$palindromic, na.rm = TRUE)
    message(sprintf("  %d palindromic SNPs identified", n_palindromic))

    # ---- Handle palindromic SNPs ----
    merged <- .handle_palindromic_snps(
      merged,
      action = action_on_palindromic,
      maf_threshold = maf_threshold
    )

    # ---- Allele alignment ----
    # Ensure effect alleles are aligned between exposure and outcome
    merged <- .align_alleles(merged)

    # ---- Flip outcome betas where alleles are on opposite strands ----
    merged <- .flip_outcome_betas(merged)

    # ---- Calculate harmonization statistics ----
    stats <- list(
      outcome_name = outcome_name,
      n_exposure_snps = nrow(exposure_instruments),
      n_outcome_snps = nrow(outcome_data),
      n_overlapping = nrow(merged),
      n_palindromic = n_palindromic,
      n_palindromic_removed = sum(merged$ambiguous, na.rm = TRUE),
      n_allele_flipped = sum(merged$allele_flipped, na.rm = TRUE),
      n_final = sum(!merged$ambiguous, na.rm = TRUE),
      action_on_palindromic = action_on_palindromic
    )

    message(sprintf("  Final harmonized SNPs: %d", stats$n_final))

    # ---- Create TwoSampleMR harmonised object (if available) ----
    harmonised_object <- NULL
    if (requireNamespace("TwoSampleMR", quietly = TRUE)) {
      tryCatch({
        # TwoSampleMR::harmonise_data expects TWO SEPARATE data frames:
        # exposure_dat with .exposure suffix, outcome_dat with .outcome suffix
        # It merges them internally by SNP

        # Filter to non-ambiguous SNPs
        non_ambiguous <- merged$ambiguous == FALSE | is.na(merged$ambiguous)
        sub <- merged[non_ambiguous]

        # Build exposure data frame (must be plain data.frame, NOT data.table)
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
        # Add optional columns if they exist
        if ("eaf.exposure" %in% names(sub)) exposure_df$eaf.exposure <- sub$eaf.exposure
        if ("pval.exposure" %in% names(sub)) exposure_df$pval.exposure <- sub$pval.exposure
        if ("samplesize.exposure" %in% names(sub)) exposure_df$samplesize.exposure <- sub$samplesize.exposure

        # Build outcome data frame
        outcome_df <- data.frame(
          SNP = tolower(sub$SNP),
          id.outcome = if ("id.outcome" %in% names(sub)) sub$id.outcome else outcome_name,
          outcome = outcome_name,
          beta.outcome = sub$beta.outcome,
          se.outcome = sub$se.outcome,
          effect_allele.outcome = toupper(sub$effect_allele.outcome),
          other_allele.outcome = toupper(sub$other_allele.outcome),
          stringsAsFactors = FALSE
        )
        # Add optional columns if they exist
        if ("eaf.outcome" %in% names(sub)) outcome_df$eaf.outcome <- sub$eaf.outcome
        if ("pval.outcome" %in% names(sub)) outcome_df$pval.outcome <- sub$pval.outcome
        if ("N.outcome" %in% names(sub)) outcome_df$samplesize.outcome <- sub$N.outcome
        if ("samplesize.outcome" %in% names(sub)) outcome_df$samplesize.outcome <- sub$samplesize.outcome
        if ("ncase.outcome" %in% names(sub)) outcome_df$ncase.outcome <- sub$ncase.outcome
        if ("ncontrol.outcome" %in% names(sub)) outcome_df$ncontrol.outcome <- sub$ncontrol.outcome

        harmonised_object <- TwoSampleMR::harmonise_data(
          exposure_dat = exposure_df,
          outcome_dat = outcome_df
        )
      }, error = function(e) {
        message(sprintf("  WARNING: Could not create TwoSampleMR object: %s", e$message))
      })
    }

    return(list(
      harmonized = merged,
      outcome_name = outcome_name,
      stats = stats,
      harmonised_object = harmonised_object
    ))

  }, error = function(e) {
    message(sprintf("ERROR in harmonization for %s: %s", outcome_name, e$message))
    return(NULL)
  })
}

# ==============================================================================
# All Outcomes Harmonization
# ==============================================================================

#' Harmonize Exposure with All Outcomes
#'
#' Iterates over all outcomes defined in mr_config and performs harmonization
#' for each using purrr::imap. Returns a named list of harmonized results.
#'
#' @param exposure_instruments Data.table of exposure instruments.
#' @param outcome_names Character vector of outcome names to process.
#'   If NULL, processes all outcomes in mr_config$outcome_ids.
#' @param parallel Whether to attempt parallel processing (default: FALSE).
#' @param save_results Whether to save harmonized data to disk (default: TRUE).
#'
#' @return A named list where each element is the result from
#'   harmonize_single_outcome() for that outcome.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' instruments <- extract_il6r_instruments()
#' all_harmonized <- harmonize_all_outcomes(instruments)
#' names(all_harmonized)
#' }
harmonize_all_outcomes <- function(
  exposure_instruments,
  outcome_names = NULL,
  parallel = FALSE,
  save_results = TRUE,
  allow_placeholder = FALSE
) {

  tryCatch({
    message("Starting harmonization for all outcomes...")

    # Determine which outcomes to process
    if (is.null(outcome_names)) {
      outcome_names <- names(mr_config$outcome_ids)
    }

    message(sprintf("  Processing %d outcomes: %s",
                    length(outcome_names),
                    paste(outcome_names, collapse = ", ")))

    # Create named list for imap
    outcome_list <- setNames(
      as.list(outcome_names),
      outcome_names
    )

    # Apply harmonization using purrr::imap
    results <- purrr::imap(outcome_list, function(outcome_name, idx) {
      message(sprintf("\n--- Outcome %s: %s ---", idx, outcome_name))

      # Use safely to catch errors without stopping the pipeline
      safe_harmonize <- purrr::safely(harmonize_single_outcome)
      result <- safe_harmonize(
        exposure_instruments = exposure_instruments,
        outcome_name = outcome_name,
        allow_placeholder = allow_placeholder
      )

      if (!is.null(result$error)) {
        message(sprintf("  ERROR for %s: %s", outcome_name, result$error$message))
        return(NULL)
      }

      return(result$result)
    })

    # Remove NULL results (failed harmonizations)
    results <- purrr::compact(results)

    successful <- length(results)
    message(sprintf("\nHarmonization complete: %d/%d outcomes successful",
                    successful, length(outcome_names)))

    # ---- Save harmonized results ----
    if (save_results && successful > 0) {
      output_dir <- mr_config$paths$data_processed
      if (!dir.exists(output_dir)) {
        dir.create(output_dir, recursive = TRUE)
      }

      for (outcome_name in names(results)) {
        outcome_file <- file.path(output_dir,
                                  sprintf("harmonized_%s.rds", outcome_name))
        saveRDS(results[[outcome_name]], outcome_file)
        message(sprintf("  Saved harmonized data for %s", outcome_name))
      }

      # Save summary table
      summary_table <- purrr::map_dfr(results, function(x) x$stats)
      summary_file <- file.path(output_dir, "harmonization_summary.csv")
      data.table::fwrite(as.data.frame(summary_table), summary_file, row.names = FALSE)
      message(sprintf("  Saved harmonization summary to %s", summary_file))
    }

    return(results)

  }, error = function(e) {
    message(sprintf("ERROR in harmonize_all_outcomes: %s", e$message))
    return(NULL)
  })
}

# ==============================================================================
# Harmonization Summary Plot
# ==============================================================================

#' Plot Harmonization Summary
#'
#' Creates a summary plot showing the number of SNPs retained at each
#' harmonization step across all outcomes.
#'
#' @param harmonized_results List of harmonization results from harmonize_all_outcomes().
#' @param save_plot Whether to save the plot (default: TRUE).
#' @param plot_dir Directory to save the plot.
#'
#' @return A ggplot object containing the harmonization summary.
#'
#' @export
#'
#' @examples
#' \dontrun{
#' all_harmonized <- harmonize_all_outcomes(instruments)
#' plot_harmonization_summary(all_harmonized)
#' }
plot_harmonization_summary <- function(
  harmonized_results,
  save_plot = mr_config$output$save_plots,
  plot_dir = mr_config$paths$figures
) {

  tryCatch({
    if (is.null(harmonized_results) || length(harmonized_results) == 0) {
      message("WARNING: No harmonization results to plot")
      return(NULL)
    }

    # Extract statistics from each outcome
    stats_list <- purrr::map(harmonized_results, ~ .x$stats)
    stats_df <- purrr::map_dfr(stats_list, as.data.frame)

    # Reshape to long format for plotting
    plot_data <- stats_df |>
      dplyr::select(outcome_name, n_overlapping, n_palindromic_removed, n_final) |>
      tidyr::pivot_longer(
        cols = c(n_overlapping, n_palindromic_removed, n_final),
        names_to = "stage",
        values_to = "n_snps"
      ) |>
      dplyr::mutate(
        stage = factor(stage,
                       levels = c("n_overlapping", "n_palindromic_removed", "n_final"),
                       labels = c("Overlapping SNPs", "Palindromic Removed", "Final SNPs"))
      )

    # Create plot
    p <- ggplot2::ggplot(plot_data, ggplot2::aes(x = stage, y = n_snps, fill = stage)) +
      ggplot2::geom_col(show.legend = FALSE, width = 0.6) +
      ggplot2::geom_text(ggplot2::aes(label = n_snps), vjust = -0.5, size = 4) +
      ggplot2::facet_wrap(~ outcome_name, scales = "free_y") +
      ggplot2::labs(
        title = "MR Harmonization Summary",
        subtitle = sprintf("%d outcomes harmonized", length(harmonized_results)),
        x = "Harmonization Stage",
        y = "Number of SNPs"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
        strip.text = ggplot2::element_text(size = 10, face = "bold"),
        panel.grid.minor = ggplot2::element_blank()
      ) +
      ggplot2::scale_fill_brewer(palette = "Set2")

    # Save plot
    if (save_plot && !is.null(plot_dir)) {
      if (!dir.exists(plot_dir)) {
        dir.create(plot_dir, recursive = TRUE)
      }

      plot_format <- mr_config$output$plot_format
      plot_dpi <- mr_config$output$plot_dpi

      ggplot2::ggsave(
        filename = file.path(plot_dir, sprintf("harmonization_summary.%s", plot_format)),
        plot = p,
        width = mr_config$output$plot_width * 1.5,
        height = mr_config$output$plot_height,
        dpi = plot_dpi
      )

      message(sprintf("  Harmonization summary plot saved to %s", plot_dir))
    }

    # Print if interactive
    if (interactive()) {
      print(p)
    }

    return(p)

  }, error = function(e) {
    message(sprintf("ERROR in harmonization summary plot: %s", e$message))
    return(NULL)
  })
}

# ==============================================================================
# Internal Helper Functions
# ==============================================================================

#' Generate Placeholder Outcome Data
#'
#' Creates synthetic outcome GWAS data for testing harmonization.
#'
#' @param exposure_instruments Data.table of exposure instruments.
#' @param outcome_name Name of the outcome.
#' @return A data.table with outcome GWAS summary statistics.
#' @keywords internal
.generate_placeholder_outcome <- function(exposure_instruments, outcome_name) {

  message(sprintf("  Generating placeholder outcome data for %s...", outcome_name))

  set.seed(hash(outcome_name) %% .Machine$integer.max)

  n_snps <- nrow(exposure_instruments)

  # Simulate outcome data with some correlation to exposure
  outcome_data <- data.table::data.table(
    SNP = exposure_instruments$SNP,
    beta = exposure_instruments$beta * runif(n_snps, 0.5, 1.5) + rnorm(n_snps, 0, 0.05),
    se = runif(n_snps, 0.03, 0.2),
    pval = NA_real_,
    eaf = exposure_instruments$eaf + runif(n_snps, -0.1, 0.1),
    effect_allele = exposure_instruments$effect_allele,
    other_allele = exposure_instruments$other_allele,
    N = sample(30000:200000, n_snps, replace = TRUE)
  )

  # Ensure EAF is in valid range
  outcome_data[, eaf := pmin(pmax(eaf, 0.01), 0.99)]

  # Calculate p-values
  outcome_data[, z := beta / se]
  outcome_data[, pval := 2 * pnorm(-abs(z))]

  return(outcome_data)
}

#' Identify Palindromic SNPs
#'
#' Flags SNPs that are palindromic (A/T or G/C) and thus strand-ambiguous.
#'
#' @param dt Data.table with effect_allele and other_allele columns.
#' @return Data.table with added 'palindromic' column.
#' @keywords internal
.identify_palindromic_snps <- function(dt) {

  dt[, palindromic := FALSE]

  # Use explicit column references to avoid NSE issues
  ea <- dt[["effect_allele"]]
  oa <- dt[["other_allele"]]

  at_snps <- (ea == "A" & oa == "T") | (ea == "T" & oa == "A")
  gc_snps <- (ea == "G" & oa == "C") | (ea == "C" & oa == "G")

  dt[at_snps | gc_snps, palindromic := TRUE]

  return(dt)
}

#' Handle Palindromic SNPs
#'
#' Applies the specified strategy for handling palindromic SNPs.
#'
#' @param dt Data.table with palindromic column.
#' @param action Action to take: "guess", "remove", or "keep".
#' @param maf_threshold MAF threshold for strand inference.
#' @return Data.table with updated 'ambiguous' column.
#' @keywords internal
.handle_palindromic_snps <- function(dt, action = "guess", maf_threshold = 0.42) {

  dt[, ambiguous := FALSE]

  palindromic_idx <- which(dt$palindromic)

  if (length(palindromic_idx) == 0) {
    return(dt)
  }

  if (action == "remove") {
    # Remove all palindromic SNPs
    dt[palindromic_idx, ambiguous := TRUE]
    message(sprintf("    Removed %d palindromic SNPs (action: remove)", length(palindromic_idx)))

  } else if (action == "guess") {
    # Use EAF to infer strand
    # If EAF < maf_threshold or EAF > (1 - maf_threshold), we can infer strand
    palindromic_flag <- dt$palindromic %in% TRUE
    can_infer <- (dt$eaf.exposure < maf_threshold | dt$eaf.exposure > (1 - maf_threshold)) &
                 palindromic_flag

    dt[can_infer, ambiguous := FALSE]
    dt[palindromic_flag & !can_infer, ambiguous := TRUE]

    n_inferred <- sum(can_infer)
    n_ambiguous <- sum(palindromic_flag & !can_infer)
    message(sprintf("    Palindromic SNPs: %d inferred by EAF, %d ambiguous (removed)",
                    n_inferred, n_ambiguous))
  }

  # action == "keep": do nothing, keep palindromic SNPs

  return(dt)
}

#' Align Alleles
#'
#' Ensures effect alleles are consistent between exposure and outcome.
#'
#' @param dt Data.table with exposure and outcome allele columns.
#' @return Data.table with aligned alleles and allele_flipped indicator.
#' @keywords internal
.align_alleles <- function(dt) {

  dt[, allele_flipped := FALSE]
  dt[, allele_mismatch := FALSE]

  # If separate exposure/outcome columns exist, use those; otherwise use unified columns
  if ("effect_allele.exposure" %in% names(dt)) {
    ea_exp_col <- "effect_allele.exposure"
    oa_exp_col <- "other_allele.exposure"
    ea_out_col <- "effect_allele.outcome"
    oa_out_col <- "other_allele.outcome"
  } else {
    ea_exp_col <- "effect_allele"
    oa_exp_col <- "other_allele"
    ea_out_col <- "effect_allele"
    oa_out_col <- "other_allele"
  }

  # Standardize alleles to uppercase
  dt[, effect_allele := stringr::str_to_upper(get(ea_exp_col))]
  dt[, other_allele := stringr::str_to_upper(get(oa_exp_col))]
  dt[, (ea_out_col) := stringr::str_to_upper(get(ea_out_col))]
  dt[, (oa_out_col) := stringr::str_to_upper(get(oa_out_col))]

  # Check if alleles match between exposure and outcome
  alleles_match <- (dt$effect_allele == dt[[ea_out_col]]) &
                   (dt$other_allele == dt[[oa_out_col]])

  alleles_opposite <- (dt$effect_allele == dt[[oa_out_col]]) &
                      (dt$other_allele == dt[[ea_out_col]])

  # SNPs where alleles don't match at all (potential error)
  dt[!alleles_match & !alleles_opposite, allele_mismatch := TRUE]

  n_mismatch <- sum(dt$allele_mismatch, na.rm = TRUE)
  if (n_mismatch > 0) {
    message(sprintf("    WARNING: %d SNPs with allele mismatch (removed)", n_mismatch))
  }

  # Remove mismatched SNPs
  dt[, allele_flipped := alleles_opposite]
  dt <- dt[allele_mismatch == FALSE & !is.na(allele_flipped)]

  # Mark SNPs where outcome alleles are on opposite strand


  n_flipped <- sum(dt$allele_flipped, na.rm = TRUE)
  if (n_flipped > 0) {
    message(sprintf("    %d SNPs with opposite strand (will flip betas)", n_flipped))
  }

  return(dt)
}

#' Flip Outcome Betas
#'
#' Flips the sign of outcome betas where alleles were on opposite strands.
#'
#' @param dt Data.table with allele_flipped and beta.outcome columns.
#' @return Data.table with corrected beta.outcome values.
#' @keywords internal
.flip_outcome_betas <- function(dt) {

  # Flip outcome beta where alleles are opposite
  dt[allele_flipped == TRUE, `:=`(beta.outcome = -beta.outcome,
      effect_allele.outcome = effect_allele, other_allele.outcome = other_allele)]
  if ("eaf.outcome" %in% names(dt)) dt[allele_flipped == TRUE, eaf.outcome := 1 - eaf.outcome]

  return(dt)
}

#' Simple hash function for reproducibility
#' @keywords internal
hash <- function(x) {
  sum(utf8ToInt(x) * seq_along(utf8ToInt(x)))
}
