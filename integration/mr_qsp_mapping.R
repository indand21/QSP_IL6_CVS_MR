#' MR-to-QSP Parameter Mapping
#'
#' Maps Mendelian Randomization (MR) causal effect estimates to QSP model
#' parameters using proportional scaling with exponential transformation.
#' Supports uncertainty propagation via Monte Carlo sampling.
#'
#' @details
#' Maps the following MR exposures/outcomes to QSP parameters:
#'   - sIL6R protein -> k_shed (shedding rate)
#'   - CRP levels -> k_CRP_syn (CRP synthesis rate)
#'   - Fibrinogen -> k_Fib_syn (fibrinogen synthesis rate)
#'   - CAD -> k_Mac_recruit (macrophage recruitment rate)
#'   - LDL -> lipid_drive (oxLDL drive factor)
#'   - Infection -> k_stat3_act (STAT3 activation rate)
#'
#' Parameter mapping uses exponential transformation to ensure positivity:
#'   param_mapped = param_baseline * exp(direction * beta * scaling_factor)
#'
#' Biological bounds enforce 10% to 10x baseline values to prevent
#' extreme parameter excursions from weak MR instruments.
#'
#' @section Dependencies:
#'   Automatically sources \code{qsp_model/qsp_config.R} to obtain
#'   baseline QSP parameters if not already available.
#'
#' @importFrom purrr map2 map2_dfr map safely
#' @importFrom dplyr mutate filter select bind_rows
#' @importFrom ggplot2 ggplot aes geom_line geom_ribbon labs theme_minimal
#' @importFrom stats rnorm setNames
#'
#' @export
#' @examples
#' \dontrun{
#' source("qsp_model/qsp_config.R")
#'
#' # Example MR results structure
#' mr_results <- data.frame(
#'   outcome = c("sIL6R", "CRP", "CAD"),
#'   beta = c(-0.15, 0.20, 0.10),
#'   se = c(0.05, 0.08, 0.04),
#'   direction = c(-1, 1, 1)
#' )
#'
#' # Map to QSP parameters
#' mapped <- map_mr_to_qsp(
#'   mr_results = mr_results,
#'   baseline_params = qsp_config$parameters
#' )
#' print(mapped$mapped_params)
#' }

# ==============================================================================
# Load QSP configuration
# ==============================================================================

.load_qsp_config <- function() {
  if (!exists("qsp_config", envir = globalenv())) {
    config_candidates <- c(
      "qsp_model/qsp_config.R",
      file.path(getwd(), "qsp_model", "qsp_config.R"),
      file.path(dirname(rstudioapi::getSourceEditorContext()$path %||% ""), "..", "qsp_model", "qsp_config.R")
    )
    for (cfg in config_candidates) {
      if (file.exists(cfg)) {
        source(cfg, local = FALSE)
        message("QSP configuration loaded from: ", cfg)
        break
      }
    }
    if (!exists("qsp_config", envir = globalenv())) {
      stop("qsp_config not found. Ensure qsp_model/qsp_config.R exists.")
    }
  }
  invisible(get("qsp_config", envir = globalenv()))
}

# ---- MR-to-QSP mapping definition ----
# Maps MR outcome names to QSP parameter names with default direction
# and scaling factors.
.mr_qsp_mapping <- data.frame(
  mr_outcome    = c("sIL6R", "CRP", "Fibrinogen", "CAD", "HF", "LDL", "Infection"),
  qsp_param     = c("k_shed", "k_CRP_syn", "k_Fib_syn", "k_Mac_recruit", "k_Fib_syn", "oxLDL_baseline", "k_stat3_act"),
  direction     = c(-1, 1, 1, 1, 1, 1, 1),  # sign of effect on QSP parameter
  scaling       = c(1.0, 1.0, 1.0, 1.0, 0.5, 0.5, 1.0),  # scaling factors (tunable)
  description   = c(
    "sIL6R levels modulate ADAM17-mediated shedding rate",
    "CRP causal effect maps to hepatic CRP synthesis",
    "Fibrinogen causal effect maps to fibrinogen synthesis",
    "CAD risk maps to macrophage recruitment in plaque",
    "Heart failure maps to fibrinogen-driven cardiac remodeling",
    "LDL levels drive oxLDL-dependent plaque formation",
    "Infection risk modulates STAT3 activation intensity"
  ),
  stringsAsFactors = FALSE
)

#' Map MR Results to QSP Parameters
#'
#' Takes MR causal effect estimates (beta, se) and maps them to
#' QSP model parameters using exponential scaling.
#'
#' @param mr_results A data.frame or data.table with columns:
#'   \describe{
#'     \item{outcome}{Character; MR outcome name (e.g., "sIL6R", "CRP")}
#'     \item{beta}{Numeric; causal effect estimate}
#'     \item{se}{Numeric; standard error of beta}
#'   }
#'   Optionally includes \code{direction} (1 or -1) to override default mapping direction.
#' @param baseline_params Named list of baseline QSP parameters.
#'   If NULL, uses qsp_config$parameters.
#' @param scaling_factors Named vector overriding default scaling factors.
#'   Partial matches allowed (only names present are overridden).
#' @param bounds Numeric vector of length 2; lower and upper bounds as
#'   multiples of baseline (default: c(0.1, 10)).
#'
#' @return A list containing:
#'   \describe{
#'     \item{mapped_params}{Named list of mapped QSP parameter values}
#'     \item{mapping_log}{Data.frame with detailed mapping audit trail}
#'     \item{warnings}{Character vector of any warnings generated}
#'   }
#'   The mapping_log data.frame includes:
#'   \describe{
#'     \item{mr_outcome}{MR outcome name}
#'     \item{qsp_param}{Target QSP parameter name}
#'     \item{beta}{MR effect size}
#'     \item{se}{Standard error}
#'     \item{direction}{Applied direction}
#'     \item{scaling}{Scaling factor applied}
#'     \item{baseline}{Baseline QSP parameter value}
#'     \item{raw_mapped}{Unbounded mapped value}
#'     \item{final_mapped}{Bounded final value}
#'     \item{fold_change}{final_mapped / baseline}
#'     \item{bounded}{Logical; whether value was clipped to bounds}
#'   }
#'
#' @export
#' @examples
#' \dontrun{
#' source("qsp_model/qsp_config.R")
#'
#' mr_results <- data.frame(
#'   outcome = c("sIL6R", "CRP"),
#'   beta = c(-0.15, 0.20),
#'   se = c(0.05, 0.08),
#'   stringsAsFactors = FALSE
#' )
#'
#' result <- map_mr_to_qsp(mr_results, qsp_config$parameters)
#' str(result$mapped_params)
#' }
map_mr_to_qsp <- function(mr_results,
                           baseline_params = NULL,
                           scaling_factors = NULL,
                           bounds = c(0.1, 10)) {

  tryCatch({
    message("Mapping MR results to QSP parameters...")

    # ---- Load QSP config ----
    cfg <- .load_qsp_config()

    # ---- Resolve baseline parameters ----
    if (is.null(baseline_params)) {
      baseline_params <- cfg$parameters
      message("  Using default qsp_config$parameters as baseline")
    }

    # ---- Ensure mr_results is data.frame ----
    if (inherits(mr_results, "data.table")) {
      mr_results <- as.data.frame(mr_results)
    }
    if (!is.data.frame(mr_results)) {
      stop("mr_results must be a data.frame or data.table")
    }

    # ---- Validate required columns ----
    required_cols <- c("outcome", "beta", "se")
    missing_cols <- setdiff(required_cols, names(mr_results))
    if (length(missing_cols) > 0) {
      stop("mr_results missing required columns: ", paste(missing_cols, collapse = ", "))
    }

    # ---- Merge with mapping definition ----
    mapping_def <- merge(
      mr_results,
      .mr_qsp_mapping,
      by.x = "outcome",
      by.y = "mr_outcome",
      all.x = FALSE  # Drop outcomes without defined mapping
    )

    unmapped <- setdiff(mr_results$outcome, mapping_def$outcome)
    warnings_vec <- character(0)
    if (length(unmapped) > 0) {
      warnings_vec <- paste("No QSP mapping defined for outcome(s):", paste(unmapped, collapse = ", "))
      message("  WARNING: ", warnings_vec)
    }

    if (nrow(mapping_def) == 0) {
      stop("No valid MR-to-QSP mappings found for provided outcomes.")
    }

    # ---- Override scaling factors if provided ----
    if (!is.null(scaling_factors)) {
      for (nm in names(scaling_factors)) {
        idx <- mapping_def$qsp_param == nm
        if (any(idx)) {
          mapping_def$scaling[idx] <- scaling_factors[nm]
        }
      }
    }

    # ---- Apply exponential mapping ----
    mapping_log <- purrr::pmap(mapping_def, function(outcome, beta, se, qsp_param,
                                                      direction, scaling, description) {

      baseline <- baseline_params[[qsp_param]]

      if (is.null(baseline)) {
        warning("QSP parameter '", qsp_param, "' not found in baseline_params; skipping.")
        return(NULL)
      }

      # Exponential transformation
      raw_mapped <- baseline * exp(direction * beta * scaling)

      # Enforce biological bounds
      lower_bound <- bounds[1] * baseline
      upper_bound <- bounds[2] * baseline
      final_mapped <- max(lower_bound, min(upper_bound, raw_mapped))
      bounded <- (final_mapped != raw_mapped)

      fold_change <- final_mapped / baseline

      data.frame(
        mr_outcome   = outcome,
        qsp_param    = qsp_param,
        beta         = beta,
        se           = se,
        direction    = direction,
        scaling      = scaling,
        baseline     = baseline,
        raw_mapped   = raw_mapped,
        final_mapped = final_mapped,
        fold_change  = fold_change,
        bounded      = bounded,
        stringsAsFactors = FALSE
      )
    })

    # Combine log entries
    log_df <- purrr::compact(mapping_log)
    if (length(log_df) > 0) {
      log_df <- dplyr::bind_rows(log_df)
    } else {
      log_df <- data.frame()
    }

    # ---- Build mapped parameter list ----
    mapped_params <- baseline_params  # start with full baseline
    for (i in seq_len(nrow(log_df))) {
      mapped_params[[log_df$qsp_param[i]]] <- log_df$final_mapped[i]
    }

    # ---- Summary ----
    n_mapped <- nrow(log_df)
    n_bounded <- sum(log_df$bounded)
    message(sprintf("  Mapped %d MR outcome(s) to QSP parameter(s)", n_mapped))
    if (n_bounded > 0) {
      message(sprintf("  %d parameter(s) clipped to biological bounds", n_bounded))
    }

    list(
      mapped_params = mapped_params,
      mapping_log   = log_df,
      warnings      = warnings_vec
    )

  }, error = function(e) {
    message("ERROR in MR-to-QSP mapping: ", e$message)
    list(
      mapped_params = NULL,
      mapping_log   = data.frame(),
      warnings      = e$message
    )
  })
}

#' Propagate MR Uncertainty via Monte Carlo Sampling
#'
#' Draws random samples from MR effect size distributions and propagates
#' through the MR-to-QSP mapping to generate posterior parameter distributions.
#'
#' @param mr_results A data.frame or data.table with columns:
#'   \code{outcome}, \code{beta}, \code{se}.
#' @param baseline_params Named list of baseline QSP parameters.
#'   If NULL, uses qsp_config$parameters.
#' @param n_samples Integer; number of Monte Carlo samples (default: 1000).
#' @param scaling_factors Named vector of scaling factor overrides.
#' @param bounds Numeric vector of length 2; bounds as multiples of baseline.
#' @param seed Integer; random seed for reproducibility (default: 20260509).
#'
#' @return A list containing:
#'   \describe{
#'     \item{posterior_samples}{Data.frame with one row per sample, columns per mapped parameter}
#'     \item{summary}{Data.frame with mean, sd, median, and 95% CI per parameter}
#'     \item{mapping_log}{Data.frame from the central (beta-based) mapping}
#'     \item{n_samples}{Number of successful samples}
#'   }
#'
#' @export
#' @examples
#' \dontrun{
#' source("qsp_model/qsp_config.R")
#'
#' mr_results <- data.frame(
#'   outcome = c("sIL6R", "CRP"),
#'   beta = c(-0.15, 0.20),
#'   se = c(0.05, 0.08),
#'   stringsAsFactors = FALSE
#' )
#'
#' mc_result <- propagate_mr_uncertainty(
#'   mr_results,
#'   qsp_config$parameters,
#'   n_samples = 500
#' )
#' print(mc_result$summary)
#' }
propagate_mr_uncertainty <- function(mr_results,
                                      baseline_params = NULL,
                                      n_samples = 1000,
                                      scaling_factors = NULL,
                                      bounds = c(0.1, 10),
                                      seed = 20260509) {

  tryCatch({
    message(sprintf("Propagating MR uncertainty via Monte Carlo (%d samples)...", n_samples))

    # ---- Load QSP config ----
    cfg <- .load_qsp_config()

    # ---- Resolve baseline parameters ----
    if (is.null(baseline_params)) {
      baseline_params <- cfg$parameters
    }

    # ---- Ensure mr_results is data.frame ----
    if (inherits(mr_results, "data.table")) {
      mr_results <- as.data.frame(mr_results)
    }

    # ---- Identify which outcomes have defined mappings ----
    mappable_outcomes <- intersect(
      mr_results$outcome,
      .mr_qsp_mapping$mr_outcome
    )

    if (length(mappable_outcomes) == 0) {
      stop("No MR outcomes have defined QSP mappings.")
    }

    mr_subset <- mr_results[mr_results$outcome %in% mappable_outcomes, ]

    # ---- Set seed ----
    set.seed(seed)

    # ---- Generate Monte Carlo samples ----
    # Sample beta from Normal(beta_hat, se) for each outcome
    safe_pmap <- purrr::safely(.mc_sample_once)

    samples <- list()
    failed <- 0

    for (i in seq_len(n_samples)) {
      # Draw sampled betas
      sampled_betas <- mr_subset
      sampled_betas$beta <- purrr::map2_dbl(mr_subset$beta, mr_subset$se,
                                             function(b, s) rnorm(1, mean = b, sd = s))

      result <- safe_pmap(
        mr_results = sampled_betas,
        baseline_params = baseline_params,
        scaling_factors = scaling_factors,
        bounds = bounds
      )

      if (!is.null(result$error)) {
        failed <- failed + 1
        next
      }

      # Extract mapped params (only those actually modified in this sample)
      if (!is.null(result$result$mapped_params) && nrow(result$result$mapping_log) > 0) {
        mapped_names <- result$result$mapping_log$qsp_param
        samples[[i]] <- purrr::map_dbl(mapped_names,
                                        function(nm) result$result$mapped_params[[nm]])
        names(samples[[i]]) <- mapped_names
      }
    }

    if (failed > 0) {
      message(sprintf("  %d/%d samples failed and were dropped", failed, n_samples))
    }

    n_successful <- length(samples)
    if (n_successful == 0) {
      stop("All Monte Carlo samples failed. Check MR results and QSP configuration.")
    }

    message(sprintf("  %d successful samples generated", n_successful))

    # ---- Build posterior samples data.frame ----
    posterior_df <- dplyr::bind_rows(
      purrr::map(samples, ~ as.data.frame(t(.x)))
    )

    # ---- Compute summary statistics ----
    param_names <- names(posterior_df)
    summary_df <- purrr::map_dfr(param_names, function(pn) {
      vals <- posterior_df[[pn]]
      data.frame(
        parameter = pn,
        mean      = mean(vals, na.rm = TRUE),
        sd        = sd(vals, na.rm = TRUE),
        median    = median(vals, na.rm = TRUE),
        q2.5      = quantile(vals, 0.025, na.rm = TRUE),
        q97.5     = quantile(vals, 0.975, na.rm = TRUE),
        cv        = sd(vals, na.rm = TRUE) / mean(vals, na.rm = TRUE),
        stringsAsFactors = FALSE
      )
    })

    # ---- Get central mapping log ----
    central_mapping <- map_mr_to_qsp(
      mr_results = mr_subset,
      baseline_params = baseline_params,
      scaling_factors = scaling_factors,
      bounds = bounds
    )

    list(
      posterior_samples = posterior_df,
      summary           = summary_df,
      mapping_log       = central_mapping$mapping_log,
      n_samples         = n_successful
    )

  }, error = function(e) {
    message("ERROR in uncertainty propagation: ", e$message)
    list(
      posterior_samples = NULL,
      summary           = NULL,
      mapping_log       = NULL,
      n_samples         = 0
    )
  })
}

# ---- Internal: single Monte Carlo sample ----
.mc_sample_once <- function(mr_results, baseline_params, scaling_factors, bounds) {
  map_mr_to_qsp(
    mr_results = mr_results,
    baseline_params = baseline_params,
    scaling_factors = scaling_factors,
    bounds = bounds
  )
}
