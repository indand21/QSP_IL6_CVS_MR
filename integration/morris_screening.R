#' Morris Screening (Elementary Effects Method)
#'
#' Performs global sensitivity screening using the Morris method of elementary
#' effects. Identifies influential vs non-influential parameters at a fraction
#' of the cost of Sobol' analysis.
#'
#' @details
#' The Morris method computes elementary effects (EE) by perturbing each
#' parameter one-at-a-time across the parameter space:
#'   - **mu_star**: Mean of absolute elementary effects (overall influence)
#'   - **sigma**: Standard deviation of elementary effects (non-linearity / interactions)
#'
#' Parameters are classified as:
#'   - **Negligible**: low mu_star, low sigma
#'   - **Linear/additive**: high mu_star, low sigma
#'   - **Non-linear/interacting**: high sigma
#'
#' This is ideal for screening 15-30 parameters down to the 5-10 that matter
#' before running expensive Sobol' analysis.
#'
#' @param output_variable Character; name of the QSP state variable to analyze.
#' @param n_levels Integer; number of levels in the Morris grid (default: 4).
#' @param n_trajectories Integer; number of Morris trajectories (default: 20).
#' @param parameter_ranges Named list; parameter [lower, upper] ranges.
#' @param time_point Numeric; time point (hours) at which to evaluate output.
#' @param verbose Logical; print progress.
#'
#' @return List containing:
#'   \describe{
#'     \item{morris_object}{Raw Morris sensitivity object}
#'     \item{ranked_table}{Data.frame with mu_star, sigma, mu, classification}
#'     \item{influential}{Character vector of influential parameter names}
#'     \item{n_model_runs}{Total model evaluations}
#'   }
#'
#' @export
run_morris_screening <- function(output_variable = "CRP",
                                  n_levels = 4,
                                  n_trajectories = 20,
                                  parameter_ranges = NULL,
                                  time_point = 72,
                                  seed = 20260509,
                                  verbose = TRUE) {

  tryCatch({
    if (verbose) message("Running Morris screening...")

    # Load QSP model
    if (!exists("qsp_config", envir = globalenv())) {
      source("qsp_model/qsp_config.R", local = FALSE)
    }
    if (!exists("qsp_ode", envir = globalenv())) {
      source("qsp_model/qsp_main.R", local = FALSE)
    }

    # Resolve parameter ranges
    if (is.null(parameter_ranges)) {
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
    }

    n_params <- length(parameter_ranges)
    param_names <- names(parameter_ranges)

    if (verbose) {
      message(sprintf("  Parameters: %d", n_params))
      message(sprintf("  Levels: %d, Trajectories: %d", n_levels, n_trajectories))
      # Morris total runs = n_trajectories * (n_params + 1)
      message(sprintf("  Total model runs: %d", n_trajectories * (n_params + 1)))
    }

    # Build model wrapper
    model_fun <- .build_morris_model_function(
      param_names, parameter_ranges, output_variable, time_point
    )

    # Run Morris screening (implemented directly — avoids sensitivity package API issues)
    # Morris: one-at-a-time perturbation across random trajectories
    set.seed(seed)

    n_params <- length(param_names)
    morris_results <- .run_morris_oat(
      model_fun = model_fun,
      param_names = param_names,
      n_trajectories = n_trajectories,
      n_levels = n_levels,
      parameter_ranges = parameter_ranges,
      verbose = verbose
    )

    # Extract and rank
    ranked_df <- .extract_morris_indices(morris_results, param_names)

    # Classify influential parameters (mu_star > threshold)
    mu_star_threshold <- 0.1 * max(ranked_df$mu_star, na.rm = TRUE)
    influential <- ranked_df$parameter[ranked_df$mu_star > mu_star_threshold &
                                       !is.na(ranked_df$mu_star)]

    if (verbose) {
      message(sprintf("  Morris screening complete. %d influential parameters:", length(influential)))
      print(ranked_df[, c("parameter", "mu_star", "sigma", "classification")])
    }

    list(
      morris_object  = morris_results,
      ranked_table   = ranked_df,
      influential    = influential,
      n_model_runs   = n_trajectories * (n_params + 1)
    )

  }, error = function(e) {
    message("ERROR in Morris screening: ", e$message)
    list(
      morris_object = NULL,
      ranked_table  = NULL,
      influential   = character(0),
      n_model_runs  = 0
    )
  })
}

# ==============================================================================
# Internal: Morris model wrapper
# ==============================================================================
.build_morris_model_function <- function(param_names, parameter_ranges,
                                          output_variable, time_point) {

  function(X) {
    n_rows <- nrow(X)
    results <- rep(NA_real_, n_rows)

    for (i in seq_len(n_rows)) {
      params <- setNames(as.list(X[i, ]), param_names)

      sim_result <- tryCatch({
        # Fast: no drug, short simulation
        deSolve::ode(
          y     = unlist(qsp_config$initial_conditions),
          times = c(0, time_point),
          func  = qsp_ode,
          parms = modifyList(qsp_config$parameters, params),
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

# ==============================================================================
# Internal: Extract Morris indices
# ==============================================================================
.extract_morris_indices <- function(morris_obj, param_names) {

  mu_star <- morris_obj$mu_star %||% rep(NA_real_, length(param_names))
  mu      <- morris_obj$mu %||% rep(NA_real_, length(param_names))
  sigma   <- morris_obj$sigma %||% rep(NA_real_, length(param_names))

  classify <- function(ms, sig) {
    if (is.na(ms)) return("unknown")
    if (ms < 0.01) return("negligible")
    if (sig / (ms + 1e-12) > 1) return("nonlinear/interacting")
    return("linear/additive")
  }

  classification <- purrr::map2_chr(mu_star, sigma, classify)

  ranked_df <- data.frame(
    parameter     = param_names,
    mu            = mu,
    mu_star       = mu_star,
    sigma         = sigma,
    classification = classification,
    stringsAsFactors = FALSE
  )

  # Sort by mu_star descending
  ranked_df <- ranked_df[order(-ranked_df$mu_star), ]
  rownames(ranked_df) <- NULL
  ranked_df
}

# ==============================================================================
# Internal: Morris OAT implementation
# ==============================================================================
.run_morris_oat <- function(model_fun, param_names, n_trajectories,
                             n_levels, parameter_ranges, verbose) {

  n_params <- length(param_names)
  n_runs <- n_trajectories * (n_params + 1)
  all_results <- rep(NA_real_, n_runs)
  run_idx <- 0

  # Store elementary effects: matrix of [n_trajectories x n_params]
  ee_matrix <- matrix(NA_real_, nrow = n_trajectories, ncol = n_params)
  colnames(ee_matrix) <- param_names

  for (t in seq_len(n_trajectories)) {
    if (verbose && t %% 5 == 0) {
      message(sprintf("  Trajectory %d/%d", t, n_trajectories))
    }

    # Generate random starting point on the grid
    grid_points <- seq(0, 1, length.out = n_levels)
    start_coords <- sample(grid_points, n_params, replace = TRUE)

    # Convert to parameter values
    start_params <- .grid_to_params(start_coords, parameter_ranges)

    # Evaluate model at starting point
    run_idx <- run_idx + 1
    y_base <- model_fun(matrix(start_params, nrow = 1))

    # Perturb each parameter one-at-a-time in random order
    perm <- sample(seq_len(n_params))
    current_coords <- start_coords

    for (j in perm) {
      # Perturb parameter j by one grid step
      delta <- 1 / (n_levels - 1)
      current_coords[j] <- current_coords[j] + delta * sample(c(-1, 1), 1)
      # Clip to [0, 1]
      current_coords[j] <- max(0, min(1, current_coords[j]))

      # Convert to parameter values and evaluate
      perturbed_params <- .grid_to_params(current_coords, parameter_ranges)
      run_idx <- run_idx + 1
      y_pert <- model_fun(matrix(perturbed_params, nrow = 1))

      # Compute elementary effect
      if (!is.na(y_base[1]) && !is.na(y_pert[1]) && abs(y_base[1]) > 1e-15) {
        ee <- abs(y_pert[1] - y_base[1]) / abs(y_base[1])
      } else if (!is.na(y_base[1]) && !is.na(y_pert[1])) {
        ee <- abs(y_pert[1] - y_base[1])
      } else {
        ee <- NA_real_
      }
      ee_matrix[t, param_names[j]] <- ee

      y_base <- y_pert  # new baseline for next perturbation
    }
  }

  # Compute Morris indices
  mu_star <- apply(abs(ee_matrix), 2, mean, na.rm = TRUE)
  mu      <- apply(ee_matrix, 2, mean, na.rm = TRUE)
  sigma   <- apply(ee_matrix, 2, sd, na.rm = TRUE)

  list(mu_star = mu_star, mu = mu, sigma = sigma, n_runs = run_idx)
}

#' Convert grid coordinates [0,1] to parameter values
#' @keywords internal
.grid_to_params <- function(coords, parameter_ranges) {
  result <- numeric(length(coords))
  for (j in seq_along(coords)) {
    rng <- parameter_ranges[[j]]
    result[j] <- rng[1] + coords[j] * (rng[2] - rng[1])
  }
  result
}
