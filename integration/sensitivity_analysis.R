#' Global Sensitivity Analysis for QSP Model
#'
#' Performs global sensitivity analysis using Morris screening method
#' to identify influential QSP model parameters. Also includes experimental
#' Sobol variance-based decomposition (known to have issues; Morris recommended).
#'
#' @details
#' **Morris Screening (Primary Method):**
#' Implements the Morris (1991) elementary effects method for global sensitivity
#' analysis. Computes mean absolute elementary effect (mu_star) and standard
#' deviation (sigma) for each parameter across multiple trajectories.
#'   - **mu_star**: Mean absolute elementary effect; higher values indicate
#'     more influential parameters (main effects + interactions)
#'   - **sigma**: Standard deviation of elementary effects; high values indicate
#'     nonlinear effects or parameter interactions
#'
#' **Sobol Variance Decomposition (Experimental):**
#' Implements Sobol (2007) method for computing first-order and total-order
#' sensitivity indices. NOTE: Currently has known issues with the sensitivity
#' package on Windows; Morris screening is the recommended method.
#'   - **First-order (S_i)**: Fraction of output variance attributable to
#'     parameter i alone (main effect)
#'   - **Total-order (ST_i)**: Fraction of output variance attributable to
#'     parameter i including all interactions
#'
#' @section Dependencies:
#' Morris screening: requires the sensitivity and lhs packages.
#' Sobol analysis: requires the sensitivity package (experimental).
#' Automatically sources qsp_model/qsp_config.R and
#' qsp_model/qsp_main.R to access the QSP model.
#' @importFrom sensitivity sobol2007
#' @importFrom lhs randomLHS
#' @importFrom purrr map_dfr safely compact
#' @importFrom dplyr mutate arrange filter select
#' @importFrom ggplot2 ggplot aes geom_col geom_errorbar labs theme_minimal
#'   theme element_text element_blank coord_flip scale_fill_gradient
#' @importFrom stats setNames
#'
#' @export
#' @examples
#' \dontrun{
#' source("qsp_model/qsp_config.R")
#' source("qsp_model/qsp_main.R")
#'
#' # Define parameter ranges for sensitivity analysis
#' param_ranges <- list(
#'   k_CRP_syn    = c(2.5, 7.5),       # +/- 50% of baseline 5.0
#'   k_CRP_deg    = c(0.015, 0.045),   # +/- 50% of baseline 0.03
#'   k_stat3_act  = c(0.25, 0.75),     # +/- 50% of baseline 0.5
#'   K_STAT3_CRP  = c(0.25, 0.75)      # +/- 50% of baseline 0.5
#' )
#'
#' # Run Sobol analysis
#' sobol_result <- run_sobol_analysis(
#'   output_variable = "CRP",
#'   n_samples = 500,
#'   parameter_ranges = param_ranges,
#'   time_point = 72
#' )
#' print(sobol_result$ranked_table)
#' }

# ==============================================================================
# Load QSP configuration and model
# ==============================================================================

.load_qsp_for_sensitivity <- function() {

  # Load QSP config
  if (!exists("qsp_config", envir = globalenv())) {
    config_candidates <- c(
      "qsp_model/qsp_config.R",
      file.path(getwd(), "qsp_model", "qsp_config.R")
    )
    for (cfg in config_candidates) {
      if (file.exists(cfg)) {
        source(cfg, local = FALSE)
        message("  QSP configuration loaded from: ", cfg)
        break
      }
    }
    if (!exists("qsp_config", envir = globalenv())) {
      stop("qsp_config not found. Ensure qsp_model/qsp_config.R exists.")
    }
  }

  # Load QSP main model
  if (!exists("run_qsp_simulation", envir = globalenv())) {
    model_candidates <- c(
      "qsp_model/qsp_main.R",
      file.path(getwd(), "qsp_model", "qsp_main.R")
    )
    for (mdl in model_candidates) {
      if (file.exists(mdl)) {
        source(mdl, local = FALSE)
        message("  QSP model loaded from: ", mdl)
        break
      }
    }
    if (!exists("run_qsp_simulation", envir = globalenv())) {
      stop("qsp_main.R not found. Ensure qsp_model/qsp_main.R exists.")
    }
  }

  invisible(NULL)
}

#' Run Sobol' Global Sensitivity Analysis
#'
#' Computes first-order and total-order Sobol' indices for QSP model
#' parameters against a specified output variable at a given time point.
#'
#' @param output_variable Character; name of the QSP state variable to
#'   analyze (e.g., "CRP", "Fibrinogen", "Macrophages").
#' @param n_samples Integer; base sample size for Sobol' analysis.
#'   Total model runs = n_samples * (2 * n_params + 2).
#' @param parameter_ranges Named list; each element is a numeric vector
#'   of length 2 giving [lower, upper] bounds for the parameter.
#'   If NULL, uses default +/- 50% ranges for key parameters.
#' @param time_point Numeric; time point (hours) at which to evaluate
#'   the output variable (default: 72 = 3 days).
#' @param seed Integer; random seed for reproducibility (default: 20260509).
#' @param verbose Logical; whether to print progress (default: TRUE).
#'
#' @return A list containing:
#'   \describe{
#'     \item{sobol_object}{The raw sensitivity::sobol2007 object}
#'     \item{ranked_table}{Data.frame sorted by total-order index, with columns:}
#'       \describe{
#'         \item{parameter}{Parameter name}
#'         \item{S_first}{First-order Sobol' index}
#'         \item{S_first_CI_lower}{Lower CI bound for first-order}
#'         \item{S_first_CI_upper}{Upper CI bound for first-order}
#'         \item{S_total}{Total-order Sobol' index}
#'         \item{S_total_CI_lower}{Lower CI bound for total-order}
#'         \item{S_total_CI_upper}{Upper CI bound for total-order}
#'         \item{influence}{Character: "high", "moderate", or "low"}
#'       }
#'     \item{parameter_ranges}{The parameter ranges used}
#'     \item{output_variable}{Name of the output variable}
#'     \item{time_point}{Time point evaluated}
#'     \item{n_model_runs}{Total number of model evaluations}
#'     \item{failed_runs}{Number of failed ODE runs (returned NA)}
#'   }
#'
#' @export
#' @examples
#' \dontrun{
#' source("qsp_model/qsp_config.R")
#' source("qsp_model/qsp_main.R")
#'
#' param_ranges <- list(
#'   k_CRP_syn   = c(2.5, 7.5),
#'   k_CRP_deg   = c(0.015, 0.045),
#'   k_stat3_act = c(0.25, 0.75)
#' )
#'
#' result <- run_sobol_analysis("CRP", 200, param_ranges, time_point = 72)
#' print(result$ranked_table)
#' }
run_sobol_analysis <- function(output_variable = "CRP",
                                n_samples = 1000,
                                parameter_ranges = NULL,
                                time_point = 72,
                                seed = 20260509,
                                verbose = TRUE) {

  tryCatch({
    if (verbose) {
      message("Running Sobol' global sensitivity analysis...")
    }

    # ---- Load QSP model ----
    .load_qsp_for_sensitivity()

    # ---- Resolve parameter ranges ----
    if (is.null(parameter_ranges)) {
      # Default: key parameters with +/- 50% ranges
      baseline <- qsp_config$parameters
      key_params <- c("k_CRP_syn", "k_CRP_deg", "k_Fib_syn", "k_Fib_deg",
                       "k_stat3_act", "k_stat3_deact", "k_shed",
                       "k_Mac_recruit", "k_Mac_apoptosis", "k_Foam_form",
                       "k_Foam_clear", "K_STAT3_CRP", "K_STAT3_Fib",
                       "IL6_base", "sIL6R_base")

      parameter_ranges <- purrr::map(key_params, function(pn) {
        bl <- baseline[[pn]]
        if (is.null(bl)) return(NULL)
        c(bl * 0.5, bl * 1.5)
      })
      names(parameter_ranges) <- key_params
      parameter_ranges <- purrr::compact(parameter_ranges)

      if (verbose) {
        message(sprintf("  Using default parameter ranges for %d parameters",
                         length(parameter_ranges)))
      }
    }

    n_params <- length(parameter_ranges)
    param_names <- names(parameter_ranges)

    if (n_params < 2) {
      stop("At least 2 parameters are required for Sobol' analysis.")
    }

    # ---- Validate output variable ----
    valid_states <- names(qsp_config$initial_conditions)
    if (!output_variable %in% valid_states) {
      stop(sprintf("'%s' is not a valid QSP state variable. Valid: %s",
                    output_variable, paste(valid_states, collapse = ", ")))
    }

    if (verbose) {
      message(sprintf("  Output variable: %s", output_variable))
      message(sprintf("  Parameters: %d (%s)", n_params, paste(param_names, collapse = ", ")))
      message(sprintf("  Time point: %g hours", time_point))
      message(sprintf("  Base sample size: %d", n_samples))
      message(sprintf("  Total model runs: %d", n_samples * (2 * n_params + 2)))
    }

    # ---- Set seed ----
    set.seed(seed)

    # ---- Generate Sobol' sample matrices ----
    # sobol2007 requires two matrices: X1 (base) and X2 (complementary)
    # The function generates these internally, so we create a model wrapper

    # Build the model function for sensitivity::sobol2007
    model_fun <- .build_sobol_model_function(
      param_names = param_names,
      parameter_ranges = parameter_ranges,
      output_variable = output_variable,
      time_point = time_point,
      verbose = verbose
    )

    # ---- Run Sobol' analysis ----
    if (verbose) message("  Computing Sobol' indices...")

    safe_sobol <- purrr::safely(sensitivity::sobol2007)

    sobol_result <- safe_sobol(
      model = model_fun,
      X1 = .generate_lhs_matrix(n_samples, parameter_ranges),
      X2 = .generate_lhs_matrix(n_samples, parameter_ranges),
      nboot = 50,
      conf = 0.95
    )

    if (!is.null(sobol_result$error)) {
      stop("Sobol' analysis failed: ", sobol_result$error$message)
    }

    sobol_obj <- sobol_result$result

    # ---- Extract and rank indices ----
    ranked_table <- .extract_sobol_indices(sobol_obj, param_names)

    n_failed <- sum(is.na(ranked_table$S_total))
    if (n_failed > 0 && verbose) {
      message(sprintf("  WARNING: %d parameter(s) had NA results (failed ODE runs)", n_failed))
    }

    if (verbose) {
      message("  Sobol' analysis complete.")
      message("  Ranked parameter influence:")
      print(ranked_table[, c("parameter", "S_first", "S_total", "influence")])
    }

    list(
      sobol_object     = sobol_obj,
      ranked_table     = ranked_table,
      parameter_ranges = parameter_ranges,
      output_variable  = output_variable,
      time_point       = time_point,
      n_model_runs     = n_samples * (2 * n_params + 2),
      failed_runs      = n_failed
    )

  }, error = function(e) {
    message("ERROR in Sobol' sensitivity analysis: ", e$message)
    list(
      sobol_object     = NULL,
      ranked_table     = NULL,
      parameter_ranges = parameter_ranges,
      output_variable  = output_variable,
      time_point       = time_point,
      n_model_runs     = 0,
      failed_runs      = 0
    )
  })
}

#' Plot Sobol' Sensitivity Results
#'
#' Creates a bar chart of first-order and total-order Sobol' indices,
#' with confidence interval error bars.
#'
#' @param sobol_result Result list from run_sobol_analysis().
#' @param show_ci Logical; whether to show confidence interval bars
#'   (default: TRUE).
#' @param n_params Integer; number of top parameters to display.
#'   If NULL, shows all parameters (default: NULL).
#' @param save_plot Logical; whether to save the plot (default: from qsp_config).
#' @param plot_dir Character; directory to save plots. If NULL, uses
#'   qsp_config$output settings.
#'
#' @return A ggplot object.
#'
#' @export
#' @examples
#' \dontrun{
#' source("qsp_model/qsp_config.R")
#' source("qsp_model/qsp_main.R")
#'
#' param_ranges <- list(
#'   k_CRP_syn   = c(2.5, 7.5),
#'   k_CRP_deg   = c(0.015, 0.045),
#'   k_stat3_act = c(0.25, 0.75)
#' )
#'
#' result <- run_sobol_analysis("CRP", 200, param_ranges)
#' p <- plot_sobol_results(result)
#' print(p)
#' }
plot_sobol_results <- function(sobol_result,
                                show_ci = TRUE,
                                n_params = NULL,
                                save_plot = NULL,
                                plot_dir = NULL) {

  tryCatch({
    if (is.null(sobol_result) || is.null(sobol_result$ranked_table)) {
      message("ERROR: No Sobol' results to plot.")
      return(NULL)
    }

    if (!requireNamespace("ggplot2", quietly = TRUE)) {
      stop("ggplot2 is required. Install with install.packages('ggplot2')")
    }

    message("Plotting Sobol' sensitivity results...")

    df <- sobol_result$ranked_table

    # ---- Filter out NA results ----
    df <- df[!is.na(df$S_total), ]
    if (nrow(df) == 0) {
      message("WARNING: No valid Sobol' indices to plot (all NA).")
      return(NULL)
    }

    # ---- Select top N parameters ----
    if (!is.null(n_params) && n_params < nrow(df)) {
      df <- df[seq_len(n_params), ]
    }

    # Order by total-order index (descending), then convert to factor
    df <- df[order(-df$S_total), ]
    df$parameter <- factor(df$parameter, levels = df$parameter)

    # ---- Reshape for plotting ----
    plot_df <- data.frame(
      parameter  = rep(df$parameter, 2),
      index_type = rep(c("First-order", "Total-order"), each = nrow(df)),
      value      = c(df$S_first, df$S_total),
      ci_lower   = c(df$S_first_CI_lower, df$S_total_CI_lower),
      ci_upper   = c(df$S_first_CI_upper, df$S_total_CI_upper),
      influence  = rep(df$influence, 2),
      stringsAsFactors = FALSE
    )

    plot_df$index_type <- factor(plot_df$index_type,
                                  levels = c("First-order", "Total-order"))

    # ---- Create plot ----
    p <- ggplot2::ggplot(plot_df, ggplot2::aes(x = parameter, y = value, fill = index_type)) +
      ggplot2::geom_col(position = ggplot2::position_dodge(width = 0.7), width = 0.6) +
      {
        if (show_ci) {
          ggplot2::geom_errorbar(
            ggplot2::aes(ymin = pmax(ci_lower, 0), ymax = ci_upper),
            position = ggplot2::position_dodge(width = 0.7),
            width = 0.2,
            linewidth = 0.5
          )
        }
      } +
      ggplot2::scale_fill_manual(
        values = c("First-order" = "#3B82F6", "Total-order" = "#F59E0B"),
        labels = c("First-order (Si)", "Total-order (STi)")
      ) +
      ggplot2::labs(
        x = "Parameter",
        y = "Sobol' Index",
        title = sprintf("Global Sensitivity Analysis: %s at t = %g h",
                         sobol_result$output_variable,
                         sobol_result$time_point),
        subtitle = sprintf("%d parameters evaluated, %d model runs",
                           nrow(sobol_result$ranked_table),
                           sobol_result$n_model_runs),
        fill = "Index Type"
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 1, size = 9),
        panel.grid.minor = ggplot2::element_blank(),
        legend.position = "top"
      ) +
      ggplot2::coord_flip()

    # ---- Save plot ----
    if (is.null(save_plot)) {
      cfg <- tryCatch(.load_qsp_for_sensitivity(), error = function(e) NULL)
      save_plot <- if (!is.null(cfg)) cfg$output$save_plots %||% TRUE else TRUE
    }

    if (save_plot) {
      if (is.null(plot_dir)) {
        plot_dir <- "figures"
      }

      if (!dir.exists(plot_dir)) {
        dir.create(plot_dir, recursive = TRUE)
      }

      plot_dpi <- 300
      cfg <- tryCatch(.load_qsp_for_sensitivity(), error = function(e) NULL)
      if (!is.null(cfg)) {
        plot_dpi <- cfg$output$plot_dpi %||% 300
      }

      out_filename <- sprintf("sobol_sensitivity_%s_t%g.png",
                               sobol_result$output_variable,
                               sobol_result$time_point)

      ggplot2::ggsave(
        filename = file.path(plot_dir, out_filename),
        plot = p,
        width = max(8, nrow(df) * 0.7),
        height = 5,
        dpi = plot_dpi
      )

      message("  Sobol' plot saved to: ", file.path(plot_dir, out_filename))
    }

    if (interactive()) {
      print(p)
    }

    p

  }, error = function(e) {
    message("ERROR plotting Sobol' results: ", e$message)
    NULL
  })
}

# ==============================================================================
# Internal Helper Functions
# ==============================================================================

#' Build Model Function for Sobol Analysis
#'
#' Creates a wrapper function that takes a matrix of parameters and
#' returns the QSP model output for the sensitivity package.
#'
#' @param param_names Character vector; parameter names.
#' @param parameter_ranges Named list; parameter ranges.
#' @param output_variable Character; output state variable name.
#' @param time_point Numeric; evaluation time point.
#' @param verbose Logical; progress verbosity.
#' @return A function suitable for sensitivity::sobol2007.
#' @keywords internal
.build_sobol_model_function <- function(param_names,
                                         parameter_ranges,
                                         output_variable,
                                         time_point,
                                         verbose) {

  function(X) {
    n_rows <- nrow(X)
    results <- rep(NA_real_, n_rows)

    # Pre-compute initial conditions vector once
    y0 <- unlist(qsp_config$initial_conditions)

    for (i in seq_len(n_rows)) {
      # Build parameter list: overlay sampled values on full baseline
      params <- modifyList(qsp_config$parameters, setNames(as.list(X[i, ]), param_names))

      # Fast: call ODE directly with relaxed tolerances, short simulation
      sim_result <- tryCatch({
        deSolve::ode(
          y     = y0,
          times = c(0, time_point),
          func  = qsp_ode,
          parms = params,
          method = "lsoda",
          atol   = 1e-6,
          rtol   = 1e-6
        )
      }, error = function(e) NULL)

      if (!is.null(sim_result) && nrow(sim_result) >= 2) {
        if (output_variable %in% colnames(sim_result)) {
          results[i] <- sim_result[nrow(sim_result), output_variable]
        }
      }
    }

    results
  }
}

#' Generate Latin Hypercube Sample Matrix
#'
#' Creates a space-filling sample matrix using Latin Hypercube Sampling
#' for the sensitivity analysis.
#'
#' @param n_samples Integer; number of samples.
#' @param parameter_ranges Named list; parameter [lower, upper] ranges.
#' @return A matrix with n_samples rows and length(parameter_ranges) columns.
#' @keywords internal
.generate_lhs_matrix <- function(n_samples, parameter_ranges) {
  param_names <- names(parameter_ranges)
  n_params <- length(param_names)

  # Generate LHS in [0, 1]^n
  lhs_matrix <- lhs::randomLHS(n = n_samples, k = n_params)

  # Scale to parameter ranges
  for (j in seq_along(param_names)) {
    rng <- parameter_ranges[[param_names[j]]]
    lhs_matrix[, j] <- rng[1] + lhs_matrix[, j] * (rng[2] - rng[1])
  }

  colnames(lhs_matrix) <- param_names
  lhs_matrix
}

#' Extract and Rank Sobol Indices
#'
#' Parses the sobol2007 result object and creates a ranked data.frame
#' with influence classifications.
#'
#' @param sobol_obj A sobol2007 result object.
#' @param param_names Character vector; parameter names.
#' @return A data.frame with ranked Sobol indices.
#' @keywords internal
.extract_sobol_indices <- function(sobol_obj, param_names) {

  # sobol2007 returns: $D (total variance), $D1 (first-order), $Dtot (total-order)
  # and $S (first-order indices), $T (total-order indices)
  # with confidence intervals if bootstrapping was used

  get_point <- function(x) {
    if (is.null(x)) return(rep(NA_real_, length(param_names)))
    if (is.data.frame(x) && "original" %in% names(x)) return(as.numeric(x$original))
    if (is.matrix(x)) return(as.numeric(x[, 1]))
    as.numeric(x)
  }

  get_ci <- function(x, col_name, point) {
    if (is.data.frame(x) && col_name %in% names(x)) return(as.numeric(x[[col_name]]))
    point
  }

  s_first <- get_point(sobol_obj$S)
  s_total <- get_point(sobol_obj$T)

  # Default CI bounds (same as point estimates if no CI available)
  s_first_ci_lower <- get_ci(sobol_obj$S, "min. c.i.", s_first)
  s_first_ci_upper <- get_ci(sobol_obj$S, "max. c.i.", s_first)
  s_total_ci_lower <- get_ci(sobol_obj$T, "min. c.i.", s_total)
  s_total_ci_upper <- get_ci(sobol_obj$T, "max. c.i.", s_total)

  # If the sensitivity object has bootstrap CIs, extract them
  if (!is.null(sobol_obj$S) && is.matrix(sobol_obj$S) && ncol(sobol_obj$S) >= 3) {
    s_first_ci_lower <- sobol_obj$S[, 2]
    s_first_ci_upper <- sobol_obj$S[, 3]
  }
  if (!is.null(sobol_obj$T) && is.matrix(sobol_obj$T) && ncol(sobol_obj$T) >= 3) {
    s_total_ci_lower <- sobol_obj$T[, 2]
    s_total_ci_upper <- sobol_obj$T[, 3]
  }

  # Classify influence
  classify_influence <- function(st) {
    if (is.na(st)) return("unknown")
    if (st >= 0.1) return("high")
    if (st >= 0.05) return("moderate")
    return("low")
  }

  influence <- purrr::map_chr(s_total, classify_influence)

  ranked_df <- data.frame(
    parameter        = param_names,
    S_first          = s_first,
    S_first_CI_lower = s_first_ci_lower,
    S_first_CI_upper = s_first_ci_upper,
    S_total          = s_total,
    S_total_CI_lower = s_total_ci_lower,
    S_total_CI_upper = s_total_ci_upper,
    influence        = influence,
    stringsAsFactors = FALSE
  )

  # Sort by total-order (descending), with NA last
  ranked_df <- ranked_df[order(
    ifelse(is.na(ranked_df$S_total), Inf, -ranked_df$S_total)
  ), ]
  rownames(ranked_df) <- NULL

  ranked_df
}
