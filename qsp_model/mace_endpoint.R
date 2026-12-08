#' MACE Time-to-Event Endpoint Module
#'
#' Links QSP biomarker dynamics (plaque vulnerability, CRP, LDL) to a
#' parametric hazard function for major adverse cardiovascular events (MACE).
#' Calibrated against CANTOS placebo arm event rates.
#'
#' @details
#' The MACE hazard follows a proportional hazards model:
#'   h(t) = h0 * exp(beta_plaque * vulnerability_index(t)
#'                   + beta_crp * log(CRP(t) / CRP_base)
#'                   + beta_ldl * (LDL(t) - LDL_base) / LDL_base)
#'
#' Cumulative MACE probability over simulation horizon:
#'   P_MACE(t) = 1 - exp(-integral_0^t h(s) ds)
#'
#' Calibration targets (CANTOS placebo arm, Ridker et al. 2017):
#'   - Annual MACE rate: ~4.5% (h0 = 4.5e-2 / 8760 hr = 5.14e-6 /hr)
#'   - Baseline CRP: ~4.2 mg/L
#'   - Baseline LDL: ~100 mg/dL
#'   - Canakinumab HR: 0.85 per ~1.7 mg/L CRP reduction
#'     -> beta_crp = log(0.85) / ((2.5 - 4.2) / 4.2) = -0.163 / -0.405 ≈ 0.40
#'   - Plaque vulnerability doubling -> ~2x MACE risk (histology evidence)
#'     -> beta_plaque ≈ log(2) / 1.0 ≈ 0.69
#'   - LDL 10% increase -> ~1.05x MACE risk (meta-analysis)
#'     -> beta_ldl ≈ log(1.05) / 0.1 ≈ 0.49
#'
#' @param t Time (hours).
#' @param y Named vector of state variables.
#' @param p Named list of model parameters.
#' @return A list \code{list(dydt, hazard, P_MACE)} containing derivatives
#'   and derived MACE quantities.
#' @export
#' @examples
#' source("qsp_model/qsp_config.R")
#' source("qsp_model/mace_endpoint.R")
#' p <- qsp_config$parameters
#' y0 <- c(MACE_cumulative = 0)
#' res <- mace_endpoint(t = 0, y = y0, p = p)
#' print(res)
mace_endpoint <- function(t, y, p) {

  with(as.list(c(y, lapply(p, unname))), {

    # ---- Safe indexing helper for atomic vectors ----
    .get <- function(name, default) {
      if (name %in% names(y)) y[[name]] else default
    }

    # ---- Read biomarker inputs ----
    # These are expected to be in the state vector or parameters
    vuln_idx <- if ("vulnerability_index" %in% names(y)) {
      y[["vulnerability_index"]]
    } else {
      # Approximate from plaque states if explicit index not present
      Mac   <- .get("Macrophages", 100)
      Foam  <- .get("Foam_cells", 20)
      Necro <- .get("Necrotic_core", 5)
      Fib   <- .get("Fibrous_cap", 50)
      (Foam + Necro) / (Fib + Fib / 2 + 1e-12)
    }

    crp_val <- .get("CRP", CRP_base %||% 20)
    ldl_val <- .get("LDL", LDL_base %||% 100)

    # ---- Baseline values ----
    crp_b <- CRP_base %||% 20
    ldl_b <- LDL_base %||% 100
    vuln_b <- vuln_baseline %||% 0.3

    # ---- Hazard coefficients ----
    h0_base      <- h0_MACE %||% (0.045 / 8760)  # 4.5% annual -> per hour
    beta_plaque  <- beta_plaque_MACE %||% 0.69
    beta_crp     <- beta_crp_MACE %||% 0.40   # positive: higher CRP → higher risk
    beta_ldl     <- beta_ldl_MACE %||% 0.49

    # ---- Compute hazard ----
    # Normalize biomarkers relative to baseline
    vuln_ratio <- vuln_idx / (vuln_b + 1e-12)
    crp_ratio  <- crp_val / (crp_b + 1e-12)
    ldl_ratio  <- (ldl_val - ldl_b) / (ldl_b + 1e-12)

    hazard <- h0_base * exp(
      beta_plaque * log(vuln_ratio + 1e-12) +
      beta_crp * log(crp_ratio + 1e-12) +
      beta_ldl * ldl_ratio
    )

    # Ensure hazard is non-negative and finite
    hazard <- max(0, min(hazard, 1e6))

    # ---- Cumulative MACE probability ----
    # dP_MACE/dt = hazard * (1 - P_MACE)  (competing risk formulation)
    p_mace <- .get("MACE_cumulative", 0)
    p_mace <- max(0, min(1, p_mace))  # Bound to [0,1]
    dMACE <- hazard * (1 - p_mace)

    # ---- Return derivatives ----
    dydt <- c(
      MACE_cumulative = dMACE
    )

    list(
      dydt = dydt,
      hazard = hazard,
      P_MACE = p_mace,
      biomarkers = c(vuln = vuln_idx, crp = crp_val, ldl = ldl_val)
    )
  })
}

#' Compute MACE-derived metrics from simulation results
#'
#' @param results Data.frame of simulation output.
#' @param p Named list of model parameters.
#' @return Named list with MACE probability, hazard, and annualized rate.
#' @export
compute_mace_metrics <- function(results, p) {

  if (!"MACE_cumulative" %in% names(results)) {
    return(list(
      P_MACE = NA_real_,
      annual_rate_pct = NA_real_,
      hazard_mean = NA_real_,
      hazard_time_series = NULL
    ))
  }

  p_mace <- tail(results$MACE_cumulative, 1)
  t_hours <- max(results$time, na.rm = TRUE)
  t_years <- t_hours / 8760

  # Annualized rate from cumulative probability
  annual_rate <- ifelse(t_years > 0,
                         -log(1 - p_mace) / t_years * 100,
                         NA_real_)

  # ---- Reconstruct hazard time-series from saved states ----
  # h(t) = h0 * exp(beta_plaque * log(vuln) + beta_crp * log(CRP/CRP_base) + beta_ldl * ldl_ratio)
  h0_base <- p$h0_MACE %||% (0.045 / 8760)
  beta_plaque <- p$beta_plaque_MACE %||% 0.69
  beta_crp <- p$beta_crp_MACE %||% 0.40
  beta_ldl <- p$beta_ldl_MACE %||% 0.49
  crp_b <- p$CRP_base %||% 20
  ldl_b <- p$LDL_base %||% 100
  vuln_b <- p$vuln_baseline %||% 0.3

  hazard_ts <- rep(NA_real_, nrow(results))
  if (all(c("Macrophages", "Foam_cells", "Necrotic_core", "Fibrous_cap") %in% names(results))) {
    for (i in seq_len(nrow(results))) {
      vuln_idx <- (results$Foam_cells[i] + results$Necrotic_core[i]) /
                  (results$Fibrous_cap[i] + results$Fibrous_cap[i] / 2 + 1e-12)
      crp_val  <- results$CRP[i] %||% crp_b
      ldl_val  <- results$LDL[i] %||% ldl_b

      vuln_ratio <- vuln_idx / (vuln_b + 1e-12)
      crp_ratio  <- crp_val / (crp_b + 1e-12)
      ldl_ratio  <- (ldl_val - ldl_b) / (ldl_b + 1e-12)

      hazard_ts[i] <- h0_base * exp(
        beta_plaque * log(vuln_ratio + 1e-12) +
        beta_crp * log(crp_ratio + 1e-12) +
        beta_ldl * ldl_ratio
      )
      hazard_ts[i] <- max(0, min(hazard_ts[i], 1e6))
    }
  }

  list(
    P_MACE = p_mace,
    annual_rate_pct = annual_rate,
    hazard_mean = mean(hazard_ts, na.rm = TRUE),
    hazard_time_series = hazard_ts,
    time_years = t_years
  )
}

# Helper: null-coalescing operator
`%||%` <- function(a, b) if (is.null(a)) b else a
