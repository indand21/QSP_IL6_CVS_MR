#' Run the Mendelian randomization pipeline
#'
#' Executes instrument selection, outcome harmonization, optional Steiger
#' directionality annotation, MR estimation, and export of the combined results.
#' Synthetic placeholder outcome data are disabled by default.
#'
#' Run with:
#'   R --vanilla --slave --no-environ -f run_mr_pipeline.R

run_mr_pipeline <- function(allow_placeholder = FALSE,
                            run_steiger = TRUE,
                            save_results = TRUE) {

  if (allow_placeholder && save_results) stop("Use save_results = FALSE for synthetic smoke tests.")
  source("mr_analysis/mr_config.R")
  source("mr_analysis/01_instrument_selection.R")
  source("mr_analysis/02_harmonization.R")
  source("mr_analysis/03_mr_analysis.R")
  if (isTRUE(run_steiger)) {
    source("mr_analysis/05_steiger_filtering.R")
  }

  dir.create(mr_config$paths$output, showWarnings = FALSE, recursive = TRUE)
  dir.create(mr_config$paths$figures, showWarnings = FALSE, recursive = TRUE)
  dir.create(mr_config$paths$data_processed, showWarnings = FALSE, recursive = TRUE)
  dir.create(mr_config$paths$instruments, showWarnings = FALSE, recursive = TRUE)

  cat("\n=============================================================\n")
  cat("  MR Pipeline: IL6R cis-pQTL instruments\n")
  cat("=============================================================\n\n")

  instruments <- extract_il6r_instruments(save_instruments = save_results)
  if (is.null(instruments) || nrow(instruments) == 0) {
    stop("No IL6R instruments were selected. Check OpenGWAS access and mr_config.")
  }

  harmonized <- harmonize_all_outcomes(
    exposure_instruments = instruments,
    save_results = save_results,
    allow_placeholder = allow_placeholder
  )
  if (is.null(harmonized) || length(harmonized) == 0) {
    stop("No outcomes were harmonized. Set allow_placeholder = TRUE only for offline smoke tests.")
  }

  if (isTRUE(run_steiger) && exists("run_steiger_filtering", mode = "function")) {
    harmonized <- lapply(harmonized, function(x) {
      if (is.null(x$harmonized)) return(x)
      steiger <- run_steiger_filtering(as.data.frame(x$harmonized))
      x$steiger <- steiger
      if (!is.null(steiger$filtered_data)) {
        x$harmonized <- data.table::as.data.table(steiger$filtered_data)
        x$harmonised_object <- NULL
      }
      x
    })
  }

  mr_results <- run_mr_all_outcomes(harmonized, save_results = save_results,
                                    expected_outcomes = names(mr_config$outcome_ids))
  if (is.null(mr_results) || length(mr_results) == 0) {
    stop("MR analysis did not produce any outcome results.")
  }

  combined <- export_mr_results(
    mr_results,
    output_path = file.path(mr_config$paths$output, "mr_results.csv"),
    save = save_results
  )

  if (save_results) plot_mr_forest(mr_results)

  cat("\nMR pipeline complete.\n")
  cat(sprintf("  Instruments: %d\n", nrow(instruments)))
  cat(sprintf("  Harmonized outcomes: %d\n", length(harmonized)))
  cat(sprintf("  MR result rows: %d\n", nrow(combined)))

  invisible(list(
    instruments = instruments,
    harmonized = harmonized,
    mr_results = mr_results,
    combined = combined
  ))
}

if (!interactive()) {
  run_mr_pipeline()
}
