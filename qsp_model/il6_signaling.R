#' IL-6 Signaling ODE Module
#'
#' ODEs for IL-6 classical (cis) and trans-signaling pathways,
#' JAK/STAT3 activation, SOCS3 negative feedback, and ADAM17-mediated
#' shedding of membrane IL-6R to soluble IL-6R.
#'
#' @details
#' The module models:
#'   * Classical signaling: IL6 + mIL6R <-> IL6:mIL6R; + gp130 -> CIS_complex
#'   * Trans-signaling: IL6 + sIL6R <-> IL6:sIL6R; + gp130 -> TS_complex
#'   * JAK/STAT3 activation driven by CIS_complex and TS_complex
#'   * SOCS3 negative feedback on STAT3 phosphorylation
#'   * ADAM17-mediated shedding of mIL6R to sIL6R
#'
#' Drug effect terms (cis_inhibit, trans_inhibit) scale from 0 (no drug)
#' to 1 (full blockade) and reduce the respective association rates.
#'
#' @param t Time (hours).
#' @param y Named vector of state variables.
#' @param p Named list of model parameters.
#' @param drug_effect List with elements \code{cis_inhibit} and \code{trans_inhibit}
#'   (each 0-1). Defaults to no inhibition if NULL.
#' @return A list \code{list(dydt)} containing the derivatives in state order.
#' @export
#' @examples
#' source("qsp_model/qsp_config.R")
#' source("qsp_model/il6_signaling.R")
#' p <- qsp_config$parameters
#' y0 <- unlist(qsp_config$initial_conditions[c(
#'   "IL6_free", "IL6_mIL6R", "IL6_sIL6R", "CIS_complex", "TS_complex",
#'   "pSTAT3", "SOCS3", "sIL6R", "Free_R"
#' )])
#' names(y0) <- c(
#'   "IL6_free", "IL6_mIL6R", "IL6_sIL6R", "CIS_complex", "TS_complex",
#'   "pSTAT3", "SOCS3", "sIL6R", "Free_R"
#' )
#' res <- il6_signaling(t = 0, y = y0, p = p, drug_effect = NULL)
#' print(res)
il6_signaling <- function(t, y, p, drug_effect = NULL) {

  # Parameters are expected to be pre-loaded by qsp_main.R
  # No additional sourcing needed here.

  with(as.list(c(y, lapply(p, unname))), {

    # ---- Internal constants ----
    gp130       <- p$gp130 %||% 10.0   # gp130 surface density (nM)
    k_deg_sIL6R <- p$k_deg_sIL6R %||% 0.04   # sIL6R degradation rate (1/hr)
    k_IL6_prod  <- p$k_IL6_prod %||% 0.0005 # IL-6 production rate (nM/hr)
    k_IL6_clear <- p$k_IL6_clear %||% 0.1    # IL-6 clearance rate (1/hr)

    # ---- Drug effect defaults ----
    if (is.null(drug_effect)) {
      cis_inhibit  <- 0.0
      trans_inhibit <- 0.0
    } else {
      cis_inhibit  <- drug_effect$cis_inhibit  %||% 0.0
      trans_inhibit <- drug_effect$trans_inhibit %||% 0.0
    }
    cis_inhibit  <- min(max(cis_inhibit,  0.0), 1.0)
    trans_inhibit <- min(max(trans_inhibit, 0.0), 1.0)

    # Effective association rates reduced by drug
    k_on_cis_eff <- k_on_cis  * (1.0 - cis_inhibit)
    k_on_ts_eff  <- k_on_ts   * (1.0 - trans_inhibit)

    # ---- Classical (cis) signaling ----
    # IL6 + mIL6R <-> IL6:mIL6R
    dIL6_mIL6R <- k_on_cis_eff * IL6_free * Free_R -
                  k_off_cis    * IL6_mIL6R -
                  k_on_gp      * IL6_mIL6R * gp130 +
                  k_off_gp     * CIS_complex

    # IL6:mIL6R + gp130 <-> CIS_complex (full hexameric complex)
    dCIS_complex <- k_on_gp * IL6_mIL6R * gp130 -
                    k_off_gp * CIS_complex

    # ---- Trans-signaling ----
    # IL6 + sIL6R <-> IL6:sIL6R
    dIL6_sIL6R <- k_on_ts_eff * IL6_free * sIL6R -
                  k_off_ts    * IL6_sIL6R -
                  k_on_gp     * IL6_sIL6R * gp130 +
                  k_off_gp    * TS_complex

    # IL6:sIL6R + gp130 <-> TS_complex
    dTS_complex <- k_on_gp * IL6_sIL6R * gp130 -
                   k_off_gp * TS_complex

    # ---- Free IL-6 balance ----
    # Production minus consumption in complexes minus clearance
    dIL6_free <- k_IL6_prod -
                 k_IL6_clear * IL6_free -
                 k_on_cis_eff * IL6_free * Free_R + k_off_cis * IL6_mIL6R -
                 k_on_ts_eff  * IL6_free * sIL6R  + k_off_ts  * IL6_sIL6R

    # ---- Free mIL6R balance ----
    # Synthesis minus binding minus shedding
    dFree_R <- k_syn_R -
               k_deg_R * Free_R -
               k_on_cis_eff * IL6_free * Free_R + k_off_cis * IL6_mIL6R -
               k_shed * ADAM17_base * Free_R

    # ---- Soluble IL-6R balance ----
    # From shedding plus IL6:sIL6R dissociation minus consumption and degradation
    dsIL6R <- k_shed * ADAM17_base * Free_R +
              k_off_ts * IL6_sIL6R -
              k_on_ts_eff * IL6_free * sIL6R -
              k_deg_sIL6R * sIL6R

    # ---- JAK/STAT3 activation ----
    # pSTAT3 driven by CIS_complex and TS_complex, inhibited by SOCS3
    # Hill-type equation: complexes drive STAT3 phosphorylation; SOCS3 inhibits
    # FIX: Added basal pSTAT3 production (k_stat3_base) for steady state
    dpSTAT3 <- k_stat3_act * (CIS_complex + TS_complex) /
               (K_socs3_inhibit + SOCS3) + k_stat3_base -
               k_stat3_deact * pSTAT3

    # ---- SOCS3 negative feedback ----
    # Induced by pSTAT3, constitutive degradation
    dSOCS3 <- k_socs3_syn * pSTAT3 -
              k_socs3_deg * SOCS3

    # ---- Return derivatives ----
    # Order must match the state vector passed to ode()
    dydt <- c(
      IL6_free   = dIL6_free,
      IL6_mIL6R  = dIL6_mIL6R,
      IL6_sIL6R  = dIL6_sIL6R,
      CIS_complex = dCIS_complex,
      TS_complex = dTS_complex,
      pSTAT3     = dpSTAT3,
      SOCS3      = dSOCS3,
      sIL6R      = dsIL6R,
      Free_R     = dFree_R
    )

    list(dydt = dydt)
  })
}

#' Compute IL-6 signaling-derived metrics
#'
#' Extracts ratios and composite metrics from a state vector or
#' simulation output for downstream analysis.
#'
#' @param y Named vector of state variables (single timepoint or matrix).
#' @param p Named list of model parameters.
#' @return Named list of derived metrics:
#'   \itemize{
#'     \item \code{cis_ratio}: CIS_complex / (CIS_complex + TS_complex)
#'     \item \code{trans_ratio}: TS_complex / (CIS_complex + TS_complex)
#'     \item \code{stat3_activity}: pSTAT3 / (pSTAT3 + K_socs3_inhibit)
#'     \item \code{socs3_level}: SOCS3 concentration
#'     \item \code{shedding_rate}: sIL6R / Free_R ratio
#'     \item \code{total_receptor}: Free_R + IL6_mIL6R + CIS_complex + Drug_R_complex
#'   }
#' @export
#' @examples
#' source("qsp_model/qsp_config.R")
#' source("qsp_model/il6_signaling.R")
#' y <- qsp_config$initial_conditions[c(
#'   "IL6_free", "IL6_mIL6R", "IL6_sIL6R", "CIS_complex", "TS_complex",
#'   "pSTAT3", "SOCS3", "sIL6R", "Free_R"
#' )]
#' metrics <- compute_signaling_metrics(y, qsp_config$parameters)
#' print(metrics)
compute_signaling_metrics <- function(y, p) {

  # Handle matrix/data.frame input (multiple timepoints)
  if (is.matrix(y) || is.data.frame(y)) {
    y <- as.list(as.data.frame(y))
  }

  val <- function(name) {
    v <- y[[name]]
    if (is.null(v)) 0 else v
  }

  CIS   <- val("CIS_complex")
  TS    <- val("TS_complex")
  pSTAT3 <- val("pSTAT3")
  SOCS3 <- val("SOCS3")
  sIL6R <- val("sIL6R")
  Free_R <- val("Free_R")
  IL6_mIL6R <- val("IL6_mIL6R")
  Drug_R <- val("Drug_R_complex")

  total_signal <- CIS + TS + 1e-12
  K_socs3 <- if (!is.null(p$K_socs3_inhibit)) p$K_socs3_inhibit else 1.0

  list(
    cis_ratio      = CIS / total_signal,
    trans_ratio    = TS / total_signal,
    stat3_activity = pSTAT3 / (pSTAT3 + K_socs3),
    socs3_level    = SOCS3,
    shedding_rate  = if (Free_R > 0) sIL6R / Free_R else 0,
    total_receptor = Free_R + IL6_mIL6R + CIS + Drug_R
  )
}

# Helper: null-coalescing operator
`%||%` <- function(a, b) if (is.null(a)) b else a
