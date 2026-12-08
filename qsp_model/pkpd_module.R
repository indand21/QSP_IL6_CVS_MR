#' PK/PD Module with Target-Mediated Drug Disposition (TMDD)
#'
#' ODEs for 2-compartment monoclonal antibody pharmacokinetics
#' coupled with TMDD for drug-receptor binding and internalization.
#'
#' @details
#' The module models:
#'   * 2-compartment PK: central and peripheral compartments
#'   * TMDD: reversible drug-receptor binding with internalization
#'   * Receptor synthesis and degradation
#'   * Dosing inputs (IV bolus, SC injection, infusion)
#'
#' Drug amount in the central compartment drives receptor binding.
#' The drug-receptor complex is internalized and degraded, contributing
#' to nonlinear (target-mediated) clearance.
#'
#' @param t Time (hours).
#' @param y Named vector of state variables.
#' @param p Named list of model parameters.
#' @param dosing List with dosing information. Supported keys:
#'   \itemize{
#'     \item \code{times}: vector of dosing times
#'     \item \code{doses}: vector of dose amounts (nM)
#'     \item \code{route}: "iv", "sc", or "infusion"
#'     \item \code{bioavail}: bioavailability fraction (for SC)
#'   }
#' @return A list \code{list(dydt)} containing the derivatives in state order.
#' @export
#' @examples
#' source("qsp_model/qsp_config.R")
#' source("qsp_model/pkpd_module.R")
#' p <- qsp_config$parameters
#' y0 <- unlist(qsp_config$initial_conditions[c(
#'   "Drug_central", "Drug_periph", "Free_R", "Drug_R_complex"
#' )])
#' names(y0) <- c("Drug_central", "Drug_periph", "Free_R", "Drug_R_complex")
#' res <- pkpd_module(t = 0, y = y0, p = p, dosing = NULL)
#' print(res)
pkpd_module <- function(t, y, p, dosing = NULL) {

  # Parameters are expected to be pre-loaded by qsp_main.R
  # No additional sourcing needed here.

  with(as.list(c(y, lapply(p, unname))), {

    # ---- Dosing input ----
    dosing_rate <- compute_dosing_input(t, dosing, Drug_central, V_c)

    # ---- 2-compartment PK ----
    # Central compartment: distribution, elimination, TMDD binding, dosing
    dDrug_central <- -(CL / V_c) * Drug_central -
                     (Q_dist / V_c) * Drug_central +
                     (Q_dist / V_p) * Drug_periph -
                     k_on * Drug_central * Free_R +
                     k_off * Drug_R_complex +
                     dosing_rate

    # Peripheral compartment: distribution from/to central
    dDrug_periph <- (Q_dist / V_c) * Drug_central -
                    (Q_dist / V_p) * Drug_periph

    # ---- TMDD: free receptor ----
    # Synthesis minus degradation, binding, and internalization of complex
    dFree_R <- k_syn_R -
               k_deg_R * Free_R -
               k_on * Drug_central * Free_R +
               k_off * Drug_R_complex

    # ---- TMDD: drug-receptor complex ----
    # Formation minus dissociation minus internalization
    dDrug_R_complex <- k_on * Drug_central * Free_R -
                       k_off * Drug_R_complex -
                       k_int * Drug_R_complex

    # ---- Return derivatives ----
    dydt <- c(
      Drug_central   = dDrug_central,
      Drug_periph    = dDrug_periph,
      Free_R         = dFree_R,
      Drug_R_complex = dDrug_R_complex
    )

    list(dydt = dydt)
  })
}

#' Compute dosing input rate at time t
#'
#' Evaluates whether a dose should be administered at the current time
#' and returns the rate of drug input into the central compartment.
#'
#' For IV bolus, dosing is handled via events in deSolve rather than
#' through a continuous rate. This function returns 0 for bolus doses
#' and the infusion rate for continuous infusion inputs.
#'
#' @param t Current time (hours).
#' @param dosing List with dosing schedule (see \code{pkpd_module}).
#' @param Drug_central Current drug amount in central compartment (nM).
#' @param V_c Central compartment volume (L).
#' @return Dosing rate in nM/hr. For bolus dosing, returns 0 (handled via events).
#' @export
#' @examples
#' dosing <- list(times = c(0, 168), doses = c(54, 54), route = "iv")
#' rate <- compute_dosing_input(t = 0, dosing = dosing, Drug_central = 0, V_c = 3.0)
#' print(rate)
compute_dosing_input <- function(t, dosing, Drug_central, V_c) {

  if (is.null(dosing) || is.null(dosing$times) || length(dosing$times) == 0) {
    return(0)
  }

  route <- dosing$route %||% "iv"

  if (route == "infusion" || route == "iv_infusion") {
    # Check if currently within an infusion window
    for (i in seq_along(dosing$times)) {
      t_dose <- dosing$times[i]
      duration <- dosing$duration %||% 1.0  # Default 1-hour infusion
      dose_nM  <- dosing$doses[i]

      if (t >= t_dose && t < t_dose + duration) {
        return(dose_nM / duration)
      }
    }
  }

  # Bolus dosing (iv or sc) is handled via events, not continuous rate
  return(0)
}

#' Apply IV bolus dose to state vector
#'
#' Modifies the state vector to reflect an instantaneous IV bolus dose
#' into the central compartment.
#'
#' @param y Named vector of state variables.
#' @param dose_nM Dose amount in nM (amount, not concentration).
#' @param V_c Central compartment volume (L).
#' @return Modified state vector with dose added to Drug_central.
#' @export
#' @examples
#' source("qsp_model/qsp_config.R")
#' source("qsp_model/pkpd_module.R")
#' y0 <- qsp_config$initial_conditions[c(
#'   "Drug_central", "Drug_periph", "Free_R", "Drug_R_complex"
#' )]
#' y_post <- apply_iv_bolus(y0, dose_nM = 54, V_c = 3.0)
#' print(y_post)
apply_iv_bolus <- function(y, dose_nM, V_c) {
  y[["Drug_central"]] <- y[["Drug_central"]] + dose_nM / V_c
  y
}

#' Apply subcutaneous dose to state vector
#'
#' For SC dosing, the dose is added to an absorption depot. If no depot
#' state exists, it is added directly to the central compartment scaled
#' by bioavailability.
#'
#' @param y Named vector of state variables.
#' @param dose_nM Dose amount in nM.
#' @param F Bioavailability fraction (0-1).
#' @return Modified state vector.
#' @export
#' @examples
#' source("qsp_model/qsp_config.R")
#' source("qsp_model/pkpd_module.R")
#' y0 <- qsp_config$initial_conditions[c(
#'   "Drug_central", "Drug_periph", "Free_R", "Drug_R_complex"
#' )]
#' y_post <- apply_sc_dose(y0, dose_nM = 5, F = 0.7)
#' print(y_post)
apply_sc_dose <- function(y, dose_nM, F = 0.7) {

  F <- min(max(F, 0), 1)

  if ("Drug_SC_depot" %in% names(y)) {
    # Add to SC depot for first-order absorption
    y[["Drug_SC_depot"]] <- y[["Drug_SC_depot"]] + dose_nM * F
  } else {
    # Direct addition to central (simplified, no absorption phase)
    V_c <- y[["V_c"]] %||% 3.0
    y[["Drug_central"]] <- y[["Drug_central"]] + (dose_nM * F) / V_c
  }

  y
}

#' Estimate steady-state trough concentration
#'
#' Analytical approximation of trough Css for a 2-compartment model
#' with linear clearance and repeated dosing.
#'
#' @param dose_nM Dose amount per administration (nM).
#' @param tau_dosing Dosing interval (hours).
#' @param CL Systemic clearance (L/hr).
#' @param V_c Central volume (L).
#' @return Estimated trough concentration at steady state (nM).
#' @export
#' @examples
#' trough <- estimate_trough_css(dose_nM = 54, tau_dosing = 672, CL = 0.015, V_c = 3.0)
#' print(trough)
estimate_trough_css <- function(dose_nM, tau_dosing, CL, V_c) {

  kel <- CL / V_c  # Elimination rate constant (1/hr)

  # Accumulation ratio for repeated dosing
  acc_ratio <- 1.0 / (1.0 - exp(-kel * tau_dosing))

  # Peak concentration after single dose (IV bolus approximation)
  C_max_single <- dose_nM / V_c

  # Steady-state peak
  C_max_ss <- C_max_single * acc_ratio

  # Trough = peak * exp(-kel * tau)
  C_trough <- C_max_ss * exp(-kel * tau_dosing)

  C_trough
}

#' Calculate receptor occupancy
#'
#' Computes fractional receptor occupancy given drug concentration
#' and dissociation constant using the Langmuir isotherm.
#'
#' @param drug_conc Free drug concentration (nM).
#' @param Kd Dissociation constant (nM).
#' @return Fractional occupancy (0-1).
#' @export
#' @examples
#' occ <- calculate_occupancy(drug_conc = 10, Kd = 0.1)
#' print(occ)
calculate_occupancy <- function(drug_conc, Kd) {
  drug_conc / (drug_conc + Kd + 1e-12)
}

# Helper: null-coalescing operator
`%||%` <- function(a, b) if (is.null(a)) b else a
