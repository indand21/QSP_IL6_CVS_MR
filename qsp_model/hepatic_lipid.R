#' Hepatic Lipid Metabolism ODE Module
#'
#' Mechanistic model of PCSK9-driven LDL cholesterol regulation via
#' IL-6/STAT3 signaling. IL-6 suppresses hepatic PCSK9 expression;
#' IL6R inhibition relieves this suppression, raising PCSK9, which
#' degrades LDL receptors and increases plasma LDL.
#'
#' @details
#' The module models:
#'   * PCSK9 production: negatively regulated by pSTAT3 (IL-6/STAT3 suppresses PCSK9)
#'   * LDL receptor abundance: inversely proportional to PCSK9 level
#'   * LDL dynamics: production minus clearance (clearance ∝ receptor abundance)
#'   * HDL dynamics: simplified empirical relationship to CRP/STAT3
#'
#' Biological rationale:
#'   - IL-6 → STAT3 → inhibits PCSK9 transcription
#'   - PCSK9 binds LDL receptors → promotes their lysosomal degradation
#'   - Fewer LDL receptors → reduced LDL clearance → hypercholesterolemia
#'   - Tocilizumab blocks IL-6 signaling → PCSK9 rises → LDL rises
#'
#' Clinical validation targets:
#'   - Tocilizumab 8 mg/kg Q4W: LDL increase ~8-15% (RA trials)
#'   - CANTOS canakinumab: LDL increase ~0.5% per 1 mg/L CRP reduction
#'
#' @param t Time (hours).
#' @param y Named vector of state variables.
#' @param p Named list of model parameters.
#' @return A list \code{list(dydt)} containing the derivatives in state order.
#' @export
#' @examples
#' source("qsp_model/qsp_config.R")
#' source("qsp_model/hepatic_lipid.R")
#' p <- qsp_config$parameters
#' y0 <- unlist(qsp_config$initial_conditions[c("PCSK9", "LDL", "HDL")])
#' names(y0) <- c("PCSK9", "LDL", "HDL")
#' res <- hepatic_lipid(t = 0, y = y0, p = p)
#' print(res)
hepatic_lipid <- function(t, y, p) {

  with(as.list(c(y, lapply(p, unname))), {

    # ---- Input: pSTAT3 from signaling module ----
    pSTAT3_in <- if (!is.null(pSTAT3)) pSTAT3 else 0.05
    pSTAT3_in <- max(pSTAT3_in, 0.001)

    # ---- PCSK9 dynamics ----
    # PCSK9 synthesis is NEGATIVELY regulated by pSTAT3
    # High STAT3 → low PCSK9; Low STAT3 (IL6R inhibition) → high PCSK9
    # Hill function: syn = syn_max * (K^n / (K^n + pSTAT3^n)) + syn_base
    n_PCSK9 <- n_STAT3_PCSK9 %||% 2.0
    K_PCSK9 <- K_STAT3_PCSK9 %||% 0.05

    stat3_inhibit <- K_PCSK9^n_PCSK9 / (K_PCSK9^n_PCSK9 + pSTAT3_in^n_PCSK9)
    syn_PCSK9 <- k_PCSK9_syn_base + k_PCSK9_syn_max * stat3_inhibit

    dPCSK9 <- syn_PCSK9 - k_PCSK9_deg * PCSK9

    # ---- LDL receptor effective abundance ----
    # PCSK9 promotes LDL receptor degradation
    # receptor_eff = receptor_base / (1 + alpha * PCSK9)
    alpha_pcsk9 <- alpha_PCSK9_receptor %||% 0.5
    # Guard denominator before division to prevent division-by-zero
    denom <- 1.0 + alpha_pcsk9 * (PCSK9 - PCSK9_base)
    receptor_fold <- 1.0 / max(denom, 0.1)  # Floor denominator at 0.1

    # ---- LDL dynamics ----
    # Production (hepatic VLDL conversion) + dietary input
    # Clearance proportional to functional LDL receptor abundance
    k_clear_eff <- k_LDL_clear_base * receptor_fold

    dLDL <- k_LDL_prod - k_clear_eff * LDL

    # ---- HDL dynamics (simplified) ----
    # HDL is modestly increased by IL6R inhibition (~5-10%)
    # Simplified: HDL production slightly reduced by STAT3 (anti-inflammatory)
    # HDL clearance is relatively constant
    hdl_stat3_effect <- 1.0 + 0.1 * (1.0 - pSTAT3_in / (pSTAT3_in + 0.1))

    dHDL <- k_HDL_prod * hdl_stat3_effect - k_HDL_deg * HDL

    # ---- Return derivatives ----
    dydt <- c(
      PCSK9 = dPCSK9,
      LDL   = dLDL,
      HDL   = dHDL
    )

    list(dydt = dydt)
  })
}

#' Compute lipid metabolism-derived metrics
#'
#' Extracts LDL/HDL fold-changes and PCSK9 level from lipid state variables.
#'
#' @param y Named vector of state variables.
#' @param p Named list of model parameters.
#' @return Named list of derived metrics:
#'   \itemize{
#'     \item \code{LDL_fold}: LDL / LDL_base
#'     \item \code{HDL_fold}: HDL / HDL_base
#'     \item \code{PCSK9_fold}: PCSK9 / PCSK9_base
#'     \item \code{LDL_pct_change}: (LDL - LDL_base) / LDL_base * 100
#'     \item \code{receptor_fold}: functional LDL receptor relative to baseline
#'   }
#' @export
compute_lipid_metrics <- function(y, p) {

  val <- function(name) {
    v <- y[[name]]
    if (is.null(v)) 0 else v
  }

  PCSK9 <- val("PCSK9")
  LDL   <- val("LDL")
  HDL   <- val("HDL")

  PCSK9_base <- if (!is.null(p$PCSK9_base)) p$PCSK9_base else 1.0
  LDL_base   <- if (!is.null(p$LDL_base))   p$LDL_base   else 100
  HDL_base   <- if (!is.null(p$HDL_base))   p$HDL_base   else 50

  alpha_pcsk9 <- if (!is.null(p$alpha_PCSK9_receptor)) p$alpha_PCSK9_receptor else 0.5
  receptor_fold <- 1.0 / (1.0 + alpha_pcsk9 * max(0, PCSK9 - PCSK9_base))

  list(
    PCSK9_fold    = PCSK9 / (PCSK9_base + 1e-12),
    LDL_fold      = LDL / (LDL_base + 1e-12),
    HDL_fold      = HDL / (HDL_base + 1e-12),
    LDL_pct_change = (LDL - LDL_base) / (LDL_base + 1e-12) * 100,
    receptor_fold = receptor_fold
  )
}

# Helper: null-coalescing operator
`%||%` <- function(a, b) if (is.null(a)) b else a
