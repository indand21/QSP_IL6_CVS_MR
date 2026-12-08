#' Virtual Cohort Simulation
#'
#' Generates a virtual population using Latin Hypercube Sampling and runs
#' QSP simulations for each virtual subject to produce population-level
#' statistics and variability visualizations.
#'
#' @details
#' The virtual cohort pipeline:
#' \enumerate{
#'   \item Samples parameters from distributions defined in
#'     \code{qsp_config$vpop$distributions} using Latin Hypercube Sampling
#'   \item Transforms uniform LHS samples to target distributions
#'     (log-normal, normal, beta) per parameter specification
#'   \item Runs QSP simulation for each virtual subject
#'   \item Computes population statistics (median, 5th/95th percentiles)
#'   \item Calculates responder rate (subjects achieving >50% CRP reduction)
#' }
#'
#' Parameter distributions follow the configuration in
#' \code{qsp_config$vpop$distributions}:
#'   - PK parameters (CL, V_c): log-normal to reflect allometric scaling
#'   - Physiological parameters (IL6_base, CRP_base): log-normal
#'   - Efficacy parameters (Emax_TCZ): beta distribution
#'
#' @section Dependencies:
#'   Requires the \code{lhs} package for Latin Hypercube Sampling.
#'   Automatically sources \code{qsp_model/qsp_config.R} and
#'   \code{qsp_model/qsp_main.R}.
#'
#' @importFrom lhs randomLHS
#' @importFrom purrr map_dfr map quietly compact
#' @importFrom dplyr mutate select filter group_by summarize arrange
#' @importFrom ggplot2 ggplot aes geom_line geom_ribbon geom_col geom_bar
#'   labs theme_minimal theme element_text element_blank
#'   scale_y_continuous facet_wrap
#' @importFrom stats quantile setNames rlnorm rnorm rbeta pnorm
#'
#' @export
#' @examples
#' \dontrun{
#' source("qsp_model/qsp_config.R")
#' source("qsp_model/qsp_main.R")
#' source("simulation/virtual_cohort.R")
#'
#' cohort <- run_virtual_cohort(
#'   n = 100,
#'   drug = "tocilizumab",
#'   dose_mg_kg = 8,
#'   regimen = "Q4W",
#'   t_end = 2016
#' )
#' print(cohort$population_stats)
#' print(cohort$crp_plot)
#' }

# ==============================================================================
# Load QSP configuration and model
# ==============================================================================

.load_qsp_for_vpop <- function() {

  if (!exists("qsp_config", envir = globalenv())) {
    config_candidates <- c(
      "qsp_model/qsp_config.R",
      file.path(getwd(), "qsp_model", "qsp_config.R")
    )
    for (cfg in config_candidates) {
      if (file.exists(cfg)) {
        source(cfg, local = FALSE)
        break
      }
    }
    if (!exists("qsp_config", envir = globalenv())) {
      stop("qsp_config not found. Ensure qsp_model/qsp_config.R exists.")
    }
  }

  if (!exists("run_qsp_simulation", envir = globalenv())) {
    model_candidates <- c(
      "qsp_model/qsp_main.R",
      file.path(getwd(), "qsp_model", "qsp_main.R")
    )
    for (mdl in model_candidates) {
      if (file.exists(mdl)) {
        source(mdl, local = FALSE)
        break
      }
    }
    if (!exists("run_qsp_simulation", envir = globalenv())) {
      stop("qsp_main.R not found. Ensure qsp_model/qsp_main.R exists.")
    }
  }

  invisible(NULL)
}

#' Run Virtual Cohort Simulation
#'
#' Generates a virtual population, runs QSP simulations for each subject,
#' and computes population-level summaries.
#'
#' @param n Integer; number of virtual subjects (default: 100).
#' @param drug Character; drug name ("tocilizumab", "ziltivekimab",
#'   "sgp130Fc") or NULL for placebo.
#' @param dose_mg_kg Numeric; dose in mg/kg.
#' @param regimen Character; dosing frequency ("QW", "Q2W", "Q4W", "Q12W").
#' @param t_end Numeric; simulation end time in hours (default: 2016).
#' @param n_doses Integer; number of doses (default: computed from regimen).
#' @param seed Integer; random seed for reproducibility (default: 20260509).
#' @param verbose Logical; whether to print progress (default: TRUE).
#'
#' @return A list containing:
#'   \describe{
#'     \item{cohort_summary}{Data.frame with one row per subject:
#'       subject_id, max_crp_reduction, trough_occupancy,
#'       auc_crp_reduction, responder (logical), plus sampled parameters}
#'     \item{individual_results}{List of QSP results for each successful subject}
#'     \item{population_stats}{Data.frame with median, 5th, 95th percentiles
#'       for CRP over time}
#'     \item{responder_rate}{Proportion of subjects with >50% CRP reduction}
#'     \item{crp_plot}{ggplot; CRP time-course with variability band}
#'     \item{waterfall_plot}{ggplot; CRP reduction waterfall by subject}
#'     \item{n_success}{Number of successful simulations}
#'     \item{n_failed}{Number of failed simulations}
#'   }
#'
#' @export
#' @examples
#' \dontrun{
#' source("qsp_model/qsp_config.R")
#' source("qsp_model/qsp_main.R")
#' source("simulation/virtual_cohort.R")
#'
#' cohort <- run_virtual_cohort(n = 50, drug = "tocilizumab",
#'                               dose_mg_kg = 8, regimen = "Q4W")
#' print(cohort$responder_rate)
#' }
run_virtual_cohort <- function(n = 100,
                                drug = "tocilizumab",
                                dose_mg_kg = 8,
                                regimen = "Q4W",
                                t_end = 2016,
                                n_doses = NULL,
                                seed = 20260509,
                                verbose = TRUE) {

  .load_qsp_for_vpop()

  set.seed(seed)

  if (verbose) {
    message(sprintf("Virtual cohort simulation: n = %d subjects", n))
    message(sprintf("  Drug: %s, dose: %g mg/kg, regimen: %s",
                     drug %||% "placebo", dose_mg_kg, regimen))
  }

  # ---- Determine n_doses ----
  if (is.null(n_doses)) {
    regimen_intervals <- c(QW = 168, Q2W = 336, Q4W = 672, Q12W = 2016, QD = 24)
    interval <- regimen_intervals[regimen] %||% 672
    n_doses <- max(1, ceiling(t_end / interval))
  }

  # ---- Sample virtual population parameters ----
  vpop_config <- qsp_config$vpop
  dist_defs <- vpop_config$distributions
  base_params <- qsp_config$parameters
  base_ic <- qsp_config$initial_conditions
  param_names <- names(dist_defs)
  for (pn in param_names) {
    center <- base_params[[pn]]
    if (dist_defs[[pn]]$dist == "lnorm") dist_defs[[pn]]$meanlog <- log(center)
    if (dist_defs[[pn]]$dist == "norm") dist_defs[[pn]]$mean <- center
    if (dist_defs[[pn]]$dist == "beta") {
      precision <- dist_defs[[pn]]$shape1 + dist_defs[[pn]]$shape2
      dist_defs[[pn]]$shape1 <- center * precision
      dist_defs[[pn]]$shape2 <- (1 - center) * precision
    }
  }

  if (length(param_names) == 0) {
    stop("No parameter distributions defined in qsp_config$vpop$distributions.")
  }

  if (verbose) {
    message(sprintf("  Sampling %d parameters from distributions", length(param_names)))
  }

  # Generate LHS samples
  lhs_matrix <- lhs::randomLHS(n = n, k = length(param_names))
  colnames(lhs_matrix) <- param_names

  # Transform to target distributions
  param_samples <- .transform_lhs_to_distributions(lhs_matrix, dist_defs)

  # ---- Clip to valid physiological ranges ----
  for (pn in param_names) {
    param_samples[, pn] <- pmax(param_samples[, pn], 1e-10)
    if (pn == "NFkB_base") {
      param_samples[, pn] <- pmax(param_samples[, pn], 0.001)
      param_samples[, pn] <- pmin(param_samples[, pn], 0.5)
    }
    if (pn == "CRP_base") {
      param_samples[, pn] <- pmax(param_samples[, pn], 5)
      param_samples[, pn] <- pmin(param_samples[, pn], 100)
    }
    if (pn == "Emax_TCZ") {
      param_samples[, pn] <- pmax(param_samples[, pn], 0.5)
      param_samples[, pn] <- pmin(param_samples[, pn], 1.0)
    }
  }
  if (verbose) {
    message(sprintf("  Virtual population generated: %d subjects x %d parameters",
                     n, length(param_names)))
  }

  # ---- Run QSP simulation for each subject (parallel) ----
  has_future <- requireNamespace("future.apply", quietly = TRUE)
  
  run_one_subject <- function(i) {
    # Source QSP config in worker process
    if (!exists("qsp_config", envir = globalenv())) {
      source("qsp_model/qsp_config.R", local = FALSE)
    }
    if (!exists("run_qsp_simulation", envir = globalenv())) {
      source("qsp_model/qsp_main.R", local = FALSE)
    }
    
    subject_params <- base_params
    for (pn in param_names) {
      subject_params[[pn]] <- unname(param_samples[i, pn])
    }
    
    ic <- base_ic
    initial_map <- c(Free_R = "R_0", IL6_free = "IL6_base", sIL6R = "sIL6R_base",
                     CRP = "CRP_base", NFkB = "NFkB_base")
    for (state in names(initial_map)) {
      pn <- initial_map[[state]]
      ic[[state]] <- as.numeric(base_ic[[state]] * subject_params[[pn]] / base_params[[pn]])
    }
    safe_run <- purrr::safely(run_qsp_simulation)
    result <- safe_run(
      drug = drug,
      dose_mg_kg = dose_mg_kg,
      regimen = regimen,
      n_doses = n_doses,
      t_end = t_end,
      parameters = subject_params, initial_conditions = ic,
      verbose = FALSE
    )
    
    if (!is.null(result$error)) {
      message(sprintf("  Subject %d failed: %s", i, result$error$message))
    }
    
    if (is.null(result$error)) {
      control <- safe_run(drug = NULL, dose_mg_kg = 0, regimen = regimen, n_doses = 0,
                          t_end = t_end, parameters = subject_params, initial_conditions = ic, verbose = FALSE)
      result$error <- control$error
      result$control <- control$result
      if (!is.null(control$error)) result$result <- NULL
    }
    result
  }
  
  if (has_future) {
    if (verbose) message("  Using parallel processing (future.apply)")
    n_workers <- min(n, max(1, parallel::detectCores() - 1), 4)
    future::plan(future::multisession, workers = n_workers)
    sim_results <- future.apply::future_lapply(seq_len(n), run_one_subject, future.seed = TRUE)
    future::plan(future::sequential)
  } else {
    sim_results <- vector("list", n)
    for (i in seq_len(n)) {
      if (verbose && i %% max(1, floor(n / 5)) == 0) {
        message(sprintf("  Simulating subject %d/%d", i, n))
      }
      sim_results[[i]] <- run_one_subject(i)
    }
  }

  # ---- Separate successes from failures ----
  successes <- purrr::map(sim_results, "result")
  failures  <- purrr::map(sim_results, "error")

  success_flags <- purrr::map_lgl(successes, ~ !is.null(.x) && !is.null(.x$results))
  n_success <- sum(success_flags)
  n_failed  <- n - n_success

  if (n_failed > 0 && verbose) {
    message(sprintf("  %d/%d simulations failed and were discarded", n_failed, n))
  }

  if (n_success == 0) {
    stop("All virtual cohort simulations failed. Check model configuration.")
  }

  # ---- Compute per-subject metrics ----
  # Use CRP at t=0 as baseline for each subject
  crp_base <- qsp_config$parameters$CRP_base %||% 20

  cohort_df <- purrr::map2_dfr(
    which(success_flags),
    successes[success_flags],
    function(idx, res) {
      df <- res$results
      times <- df$time
      crp   <- df$CRP
      drug_central <- df$Drug_central

      # Max CRP reduction vs subject's own baseline (t=0)
      crp_peak <- crp[1]
      crp_min <- min(crp, na.rm = TRUE)
      max_red <- max(0, (crp_peak - crp_min) / crp_peak * 100)

      trough_occ <- qsp_trough_occupancy(res, regimen)
      control <- sim_results[[idx]]$control$results
      crp_auc_treated <- trapz(times, crp)
      crp_auc_baseline <- trapz(control$time, control$CRP)
      auc_red <- 100 * (1 - crp_auc_treated / crp_auc_baseline)

      # Build row with sampled parameters
      row <- data.frame(
        subject_id       = idx,
        max_crp_reduction = max_red,
        trough_occupancy = trough_occ,
        auc_crp_reduction = auc_red,
        responder        = max_red > 50,
        stringsAsFactors = FALSE
      )

      # Append sampled parameter values
      for (pn in param_names) {
        row[[pn]] <- param_samples[idx, pn]
      }

      row
    }
  )

  # ---- Responder rate ----
  responder_rate <- mean(cohort_df$responder, na.rm = TRUE)

  if (verbose) {
    message(sprintf("  Responder rate (>50%% CRP reduction): %.1f%%", responder_rate * 100))
    message(sprintf("  Median CRP reduction: %.1f%%", median(cohort_df$max_crp_reduction)))
  }

  # ---- Population CRP time-course statistics ----
  # Aggregate CRP across successful simulations at aligned time points
  all_crp <- purrr::map_dfr(successes[success_flags], function(res) {
    df <- res$results
    df$.subject <- seq_len(nrow(df))  # placeholder
    df[, c("time", "CRP")]
  })

  # Compute percentiles at each unique time point
  unique_times <- sort(unique(all_crp$time))

  pop_stats <- purrr::map_dfr(unique_times, function(t_val) {
    vals <- all_crp$CRP[all_crp$time == t_val]
    vals <- vals[!is.na(vals)]
    if (length(vals) == 0) {
      return(data.frame(
        time = t_val, crp_median = NA, crp_p05 = NA, crp_p95 = NA,
        crp_p25 = NA, crp_p75 = NA, stringsAsFactors = FALSE
      ))
    }
    data.frame(
      time       = t_val,
      crp_median = median(vals),
      crp_p05    = quantile(vals, 0.05),
      crp_p95    = quantile(vals, 0.95),
      crp_p25    = quantile(vals, 0.25),
      crp_p75    = quantile(vals, 0.75),
      stringsAsFactors = FALSE
    )
  })

  # ---- Generate plots ----
  crp_plot       <- .plot_crp_distribution(pop_stats, crp_base)
  waterfall_plot <- .plot_waterfall(cohort_df)

  list(
    cohort_summary    = cohort_df,
    individual_results = purrr::compact(successes[success_flags]),
    placebo_results = lapply(sim_results[success_flags], "[[", "control"),
    sampling_distributions = dist_defs,
    population_stats  = pop_stats,
    responder_rate    = responder_rate,
    crp_plot          = crp_plot,
    waterfall_plot    = waterfall_plot,
    n_success         = n_success,
    n_failed          = n_failed
  )
}

#' Transform LHS Samples to Target Distributions
#'
#' Converts uniform [0,1] Latin Hypercube samples to the specified
#' target distributions (log-normal, normal, beta).
#'
#' @param lhs_matrix Matrix of uniform [0,1] samples (n x k).
#' @param dist_defs Named list of distribution specifications. Each
#'   element has \code{dist} ("lnorm", "norm", "beta") and corresponding
#'   parameters (meanlog/sdlog, mean/sd, shape1/shape2).
#' @return Matrix with transformed samples, same dimensions as input.
#' @keywords internal
.transform_lhs_to_distributions <- function(lhs_matrix, dist_defs) {

  param_names <- colnames(lhs_matrix)
  n <- nrow(lhs_matrix)
  out_matrix <- matrix(0, nrow = n, ncol = length(param_names))
  colnames(out_matrix) <- param_names

  for (j in seq_along(param_names)) {
    pn <- param_names[j]
    u  <- lhs_matrix[, j]
    def <- dist_defs[[pn]]

    if (is.null(def)) next

    out_matrix[, j] <- switch(def$dist,
      "lnorm" = {
        stats::qlnorm(u, meanlog = def$meanlog, sdlog = def$sdlog)
      },
      "norm" = {
        stats::qnorm(u, mean = def$mean, sd = def$sd)
      },
      "beta" = {
        stats::qbeta(u, shape1 = def$shape1, shape2 = def$shape2)
      },
      {
        warning("Unknown distribution '", def$dist, "' for parameter '", pn, "'; using uniform.")
        u
      }
    )
  }

  out_matrix
}

#' Trapezoidal Integration (shared with dose_response.R)
#' @keywords internal
trapz <- function(x, y) {
  stopifnot(length(x) == length(y))
  n <- length(x)
  if (n < 2) return(0)
  dx <- diff(x)
  y_avg <- (head(y, -1) + tail(y, -1)) / 2
  sum(dx * y_avg)
}

#' Plot CRP Time-Course with Population Variability
#'
#' Creates a ggplot of median CRP with 5th-95th percentile band.
#'
#' @param pop_stats Data.frame from run_virtual_cohort()$population_stats.
#' @param crp_base Numeric; baseline CRP value for reference line.
#' @param save Logical; whether to save the plot.
#' @param plot_dir Character; directory to save plots.
#' @return A ggplot object.
#' @keywords internal
.plot_crp_distribution <- function(pop_stats, crp_base = 20,
                                    save = NULL, plot_dir = "figures") {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required. Install with install.packages('ggplot2')")
  }

  df <- pop_stats[complete.cases(pop_stats[, c("time", "crp_median", "crp_p05", "crp_p95")]), ]
  if (nrow(df) == 0) {
    message("WARNING: No population stats to plot.")
    return(NULL)
  }

  # Convert time to days for readability
  df$days <- df$time / 24

  p <- ggplot2::ggplot(df, ggplot2::aes(x = days)) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = crp_p05, ymax = crp_p95),
      fill = "#2563EB", alpha = 0.2
    ) +
    ggplot2::geom_ribbon(
      ggplot2::aes(ymin = crp_p25, ymax = crp_p75),
      fill = "#2563EB", alpha = 0.3
    ) +
    ggplot2::geom_line(ggplot2::aes(y = crp_median), color = "#2563EB", linewidth = 1) +
    ggplot2::geom_hline(
      yintercept = crp_base, linetype = "dashed", color = "gray50", linewidth = 0.8
    ) +
    ggplot2::labs(
      x = "Time (days)",
      y = "CRP (nM)",
      title = "Virtual Cohort CRP Time-Course",
      subtitle = "Median, interquartile range and 5th to 95th percentiles of simulated subjects"
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "top"
    )

  if (is.null(save)) {
    save <- qsp_config$output$save_plots %||% TRUE
  }

  if (save) {
    if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
    out_file <- file.path(plot_dir, "vpop_crp_timecourse.png")
    ggplot2::ggsave(out_file, p, width = 8, height = 5,
                     dpi = qsp_config$output$plot_dpi %||% 300)
    message("  CRP distribution plot saved to: ", out_file)
  }

  p
}

#' Plot CRP Reduction Waterfall
#'
#' Creates a ggplot waterfall chart of CRP reduction sorted by magnitude.
#'
#' @param cohort_df Data.frame from run_virtual_cohort()$cohort_summary.
#' @param save Logical; whether to save the plot.
#' @param plot_dir Character; directory to save plots.
#' @return A ggplot object.
#' @keywords internal
.plot_waterfall <- function(cohort_df, save = NULL, plot_dir = "figures") {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("ggplot2 is required. Install with install.packages('ggplot2')")
  }

  df <- cohort_df[order(-cohort_df$max_crp_reduction), ]
  df$subject_rank <- seq_len(nrow(df))
  df$responder_label <- ifelse(df$responder, "Responder", "Non-responder")

  p <- ggplot2::ggplot(df, ggplot2::aes(x = subject_rank, y = max_crp_reduction,
                                         fill = responder_label)) +
    ggplot2::geom_col(width = 0.9) +
    ggplot2::geom_hline(
      yintercept = 50, linetype = "dashed", color = "red", linewidth = 1
    ) +
    ggplot2::scale_fill_manual(
      values = c("Responder" = "#22C55E", "Non-responder" = "#F87171"),
      name = "Response"
    ) +
    ggplot2::labs(
      x = "Subject (sorted by response)",
      y = "Maximum CRP Reduction (%)",
      title = "CRP Reduction Waterfall Plot",
      subtitle = sprintf("Responder rate: %.1f%% (>50%% reduction)",
                          mean(df$responder) * 100)
    ) +
    ggplot2::scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 20)) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      panel.grid.minor = ggplot2::element_blank(),
      legend.position = "top",
      axis.text.x = ggplot2::element_blank()
    )

  if (is.null(save)) {
    save <- qsp_config$output$save_plots %||% TRUE
  }

  if (save) {
    if (!dir.exists(plot_dir)) dir.create(plot_dir, recursive = TRUE)
    out_file <- file.path(plot_dir, "vpop_waterfall.png")
    ggplot2::ggsave(out_file, p, width = 10, height = 5,
                     dpi = qsp_config$output$plot_dpi %||% 300)
    message("  Waterfall plot saved to: ", out_file)
  }

  p
}

# Helper: null-coalescing operator
`%||%` <- function(a, b) if (is.null(a)) b else a
