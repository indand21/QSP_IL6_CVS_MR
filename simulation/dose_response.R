#' Dose-Response Simulation
#'
#' Runs QSP dose-response simulations across dose levels and regimens,
#' computes target occupancy and efficacy curves, and generates publication-
#' ready plots.
#'
#' @details
#' For each dose x regimen combination, the function:
#' \enumerate{
#'   \item Runs a PLACEBO (untreated) simulation to establish baseline CRP
#'   \item Runs the full QSP simulation via \code{run_qsp_simulation()}
#'   \item Computes trough target occupancy at steady-state
#'   \item Computes AUC-based CRP reduction (primary efficacy metric)
#'   \item Computes nadir CRP and time-to-nadir
#' }
#'
#' @section Dependencies:
#'   Automatically sources \code{qsp_model/qsp_config.R} and
#'   \code{qsp_model/qsp_main.R} to access the QSP model.
#'
#' @export
run_dose_response <- function(drug = "tocilizumab",
                               doses = c(0.1, 1, 4, 8, 12, 16),
                               regimens = c("Q2W", "Q4W"),
                               t_end = 2016,
                               n_doses = NULL,
                               verbose = TRUE) {

  # Load QSP
  if (!exists("qsp_config", envir = globalenv())) {
    source("qsp_model/qsp_config.R", local = FALSE)
  }
  if (!exists("run_qsp_simulation", envir = globalenv())) {
    source("qsp_model/qsp_main.R", local = FALSE)
  }

  if (verbose) {
    message(sprintf("Running dose-response: drug = %s", drug %||% "placebo"))
    message(sprintf("  Doses: %s mg/kg", paste(doses, collapse = ", ")))
    message(sprintf("  Regimens: %s", paste(regimens, collapse = ", ")))
  }

  # Build grid
  combo_grid <- expand.grid(dose_mg_kg = doses, regimen = regimens, stringsAsFactors = FALSE)

  regimen_intervals <- c(QW = 168, Q2W = 336, Q4W = 672, Q12W = 2016, QD = 24)
  combo_grid$n_doses <- vapply(combo_grid$regimen, function(reg) {
    length(compute_dosing_times(reg, n_doses, t_end))
  }, integer(1))
  base_params <- qsp_config$parameters

  # ---- Placebo baselines per regimen (parallel) ----
  if (verbose) message("  Running placebo baseline simulations...")
  
  # Setup parallel backend
  has_future <- requireNamespace("future.apply", quietly = TRUE)
  if (has_future) {
    if (verbose) message("  Using parallel processing (future.apply)")
  }
  
  unique_regs <- unique(combo_grid$regimen)
  run_placebo <- function(reg) {
    n_d <- length(compute_dosing_times(reg, n_doses, t_end))
    pr <- tryCatch(run_qsp_simulation(
      drug = NULL, dose_mg_kg = 0, regimen = reg,
      n_doses = n_d, t_end = t_end, parameters = base_params, verbose = FALSE), error = function(e) NULL)
    if (!is.null(pr)) {
      message(sprintf("    %s placebo AUC: %.0f (max CRP: %.2f)",
        reg, pracma::trapz(pr$results$time, pr$results$CRP), max(pr$results$CRP, na.rm = TRUE)))
    }
    pr
  }
  
  if (has_future) {
    future::plan(future::multisession, workers = min(4, length(unique_regs)))
    placebo_results <- future.apply::future_lapply(unique_regs, run_placebo, future.seed = TRUE)
    future::plan(future::sequential)
  } else {
    placebo_results <- lapply(unique_regs, run_placebo)
  }
  names(placebo_results) <- unique_regs

  # ---- Drug simulations (parallel) ----
  if (verbose) message(sprintf("  Running %d drug simulations...", nrow(combo_grid)))
  
  run_one <- function(i) {
    row <- combo_grid[i, ]
    tryCatch(run_qsp_simulation(
      drug = drug, dose_mg_kg = row$dose_mg_kg, regimen = row$regimen,
      n_doses = row$n_doses, t_end = t_end, parameters = base_params, verbose = FALSE), error = function(e) NULL)
  }
  
  if (has_future) {
    future::plan(future::multisession, workers = max(1L, min(4L, parallel::detectCores() - 1L)))
    results_list <- future.apply::future_lapply(seq_len(nrow(combo_grid)), run_one, future.seed = TRUE)
    future::plan(future::sequential)
  } else {
    results_list <- lapply(seq_len(nrow(combo_grid)), run_one)
  }

  # ---- Compute summary using placebo AUC as baseline ----
  summary_list <- list()
  for (i in seq_len(nrow(combo_grid))) {
    row <- combo_grid[i, ]
    res <- results_list[[i]]
    plc <- placebo_results[[row$regimen]]

    if (is.null(res) || is.null(res$results)) {
      summary_list[[i]] <- data.frame(
        dose_mg_kg = row$dose_mg_kg, regimen = row$regimen,
        trough_occupancy = NA_real_, auc_crp_reduction = NA_real_,
        nadir_crp = NA_real_, time_to_nadir = NA_real_,
        crp_auc_treated = NA_real_, crp_auc_baseline = NA_real_,
        stringsAsFactors = FALSE)
      next
    }

    df <- res$results
    times <- df$time
    crp <- df$CRP
    drug_central <- df$Drug_central

    trough_occ <- qsp_trough_occupancy(res, row$regimen)

    # AUC-based CRP reduction vs placebo AUC (PRIMARY efficacy metric)
    if (!is.null(plc) && !is.null(plc$results)) {
      plc_auc <- trapz(plc$results$time, plc$results$CRP)
    } else {
      stop("Missing untreated comparator for ", row$regimen)
    }
    treated_auc <- trapz(times, crp)
    auc_red <- (plc_auc - treated_auc) / plc_auc * 100

    # Nadir CRP and time-to-nadir (secondary metrics)
    crp_min <- min(crp, na.rm = TRUE)
    time_nadir <- times[which.min(crp)]

    summary_list[[i]] <- data.frame(
      dose_mg_kg = row$dose_mg_kg, regimen = row$regimen,
      trough_occupancy = trough_occ,
      auc_crp_reduction = auc_red,
      nadir_crp = crp_min,
      time_to_nadir = time_nadir,
      crp_auc_treated = treated_auc,
      crp_auc_baseline = plc_auc,
      stringsAsFactors = FALSE)
  }

  summary_df <- do.call(rbind, summary_list)
  summary_df <- summary_df[order(summary_df$regimen, summary_df$dose_mg_kg), ]
  rownames(summary_df) <- NULL

  if (verbose) {
    message("  Dose-response summary:")
    occ_vals <- summary_df$trough_occupancy[!is.na(summary_df$trough_occupancy)]
    if (length(occ_vals) > 0) {
      message(sprintf("    Occupancy: %.1f%% - %.1f%%", min(occ_vals)*100, max(occ_vals)*100))
    }
    auc_vals <- summary_df$auc_crp_reduction[!is.na(summary_df$auc_crp_reduction)]
    if (length(auc_vals) > 0) {
      message(sprintf("    AUC CRP reduction: %.1f%% - %.1f%%", min(auc_vals), max(auc_vals)))
    }
  }

  occupancy_plot <- .plot_occupancy(summary_df)
  efficacy_plot  <- .plot_efficacy(summary_df)

  list(summary = summary_df, individual_results = results_list, placebo_results = placebo_results,
       occupancy_plot = occupancy_plot, efficacy_plot = efficacy_plot)
}

trapz <- function(x, y) {
  stopifnot(length(x) == length(y))
  n <- length(x)
  if (n < 2) return(0)
  dx <- diff(x)
  y_avg <- (head(y, -1) + tail(y, -1)) / 2
  sum(dx * y_avg)
}

.plot_occupancy <- function(summary, save = NULL, plot_dir = "figures") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) { message("  ggplot2 not available"); return(NULL) }
  df <- summary[!is.na(summary$trough_occupancy), ]
  if (nrow(df) == 0) return(NULL)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = dose_mg_kg, y = trough_occupancy * 100, color = regimen)) +
    ggplot2::geom_point(size = 3) + ggplot2::geom_line(linewidth = 1) +
    ggplot2::scale_x_log10(breaks = scales::trans_breaks("log10", function(x) 10^x),
      labels = scales::trans_format("log10", scales::math_format(10^.x))) +
    ggplot2::scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 20)) +
    ggplot2::labs(x = "Dose (mg/kg, log scale)", y = "Pre-dose occupancy proxy (%)",
      title = "Dose-Occupancy Relationship", subtitle = "Central drug concentration at the end of the last complete dosing interval") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "top")
  if (is.null(save)) save <- qsp_config$output$save_plots %||% TRUE
  if (save) {
    if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
    ggplot2::ggsave(file.path(plot_dir, "dose_occupancy.png"), p, width = 8, height = 5,
      dpi = qsp_config$output$plot_dpi %||% 300)
    message("  Occupancy plot saved.")
  }
  p
}

.plot_efficacy <- function(summary, save = NULL, plot_dir = "figures") {
  if (!requireNamespace("ggplot2", quietly = TRUE)) { message("  ggplot2 not available"); return(NULL) }
  df <- summary[!is.na(summary$auc_crp_reduction), ]
  if (nrow(df) == 0) return(NULL)
  p <- ggplot2::ggplot(df, ggplot2::aes(x = dose_mg_kg, y = auc_crp_reduction, color = regimen)) +
    ggplot2::geom_point(size = 3) + ggplot2::geom_line(linewidth = 1) +
    ggplot2::scale_x_log10(breaks = scales::trans_breaks("log10", function(x) 10^x),
      labels = scales::trans_format("log10", scales::math_format(10^.x))) +
    ggplot2::scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 20)) +
    ggplot2::labs(x = "Dose (mg/kg, log scale)", y = "AUC CRP Reduction (%)",
      title = "Dose-Efficacy Relationship", subtitle = "AUC-based CRP reduction vs placebo baseline by dose and regimen") +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(panel.grid.minor = ggplot2::element_blank(), legend.position = "top")
  if (is.null(save)) save <- qsp_config$output$save_plots %||% TRUE
  if (save) {
    if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
    ggplot2::ggsave(file.path(plot_dir, "dose_efficacy.png"), p, width = 8, height = 5,
      dpi = qsp_config$output$plot_dpi %||% 300)
    message("  Efficacy plot saved.")
  }
  p
}

`%||%` <- function(a, b) if (is.null(a)) b else a
