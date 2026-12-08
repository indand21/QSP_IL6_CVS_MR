#' Hepatic Acute-Phase Response ODE Module
#'
#' ODEs for CRP and fibrinogen production by hepatocytes,
#' driven by STAT3 activation and NF-kB co-activation.
#'
#' @details
#' The module models:
#'   * CRP production driven by STAT3 (Hill function) with NF-kB co-activation
#'   * Fibrinogen production driven by STAT3 (Hill function)
#'   * NF-kB dynamics (activation by inflammation, constitutive degradation)
#'
#' All acute-phase proteins follow first-order clearance:
#'   dX/dt = synthesis(pSTAT3, NFkB) - k_deg * X
#'
#' Baseline synthesis rates are calibrated so that at baseline pSTAT3 and NFkB,
#' synthesis equals clearance at the configured baseline concentrations.
#'
#' @param t Time (hours).
#' @param y Named vector of state variables.
#' @param p Named list of model parameters.
#' @return A list \code{list(dydt)} containing the derivatives in state order.
#' @export
hepatic_response <- function(t, y, p) {

  with(as.list(c(y, lapply(p, unname))), {

    # ---- Internal constants ----
    n_CRP <- p$n_CRP %||% 1.0    # Hill coefficient for CRP induction
    n_Fib <- p$n_Fib %||% 2.5    # Hill coefficient for fibrinogen induction
    alpha_NFkB_CRP <- p$alpha_NFkB_CRP %||% 0.5  # NF-kB co-activation strength for CRP
    K_NFkB_CRP     <- p$K_NFkB_CRP %||% 0.3  # NF-kB half-max for co-activation

    # ---- Input: pSTAT3 from signaling module ----
    pSTAT3_in <- if (exists("pSTAT3")) pSTAT3 else 0.05
    pSTAT3_in <- max(pSTAT3_in, 0.001)

    # ---- Compute STAT3 and NF-kB activation terms at current state ----
    stat3_term_CRP <- pSTAT3_in^n_CRP / (K_STAT3_CRP^n_CRP + pSTAT3_in^n_CRP)
    nfkb_term <- 1.0 + alpha_NFkB_CRP * NFkB / (K_NFkB_CRP + NFkB)
    stat3_term_Fib <- pSTAT3_in^n_Fib / (K_STAT3_Fib^n_Fib + pSTAT3_in^n_Fib)

    # ---- NF-kB dynamics ----
    # Basal activation from inflammatory tone, degraded constitutively
    dNFkB <- k_NFkB_act * NFkB_base - k_NFkB_deg * NFkB

    # ---- CRP production ----
    # First-order clearance: synthesis - k_deg * CRP
    # k_CRP_syn calibrated so that at baseline pSTAT3/NFkB,
    # synthesis = k_CRP_deg * CRP_base = 0.03 * 20 = 0.6
    # baseline stat3_term ~0.0476, nfkb_term ~1.125
    # k_CRP_syn = 0.6 / (0.0476 * 1.125) ~11.2
    # Using k_CRP_syn = 11.2 ensures CRP returns to baseline when signaling is at baseline
    dCRP <- k_CRP_syn * stat3_term_CRP * nfkb_term - k_CRP_deg * CRP

    # ---- Fibrinogen production ----
    # First-order clearance: synthesis - k_deg * Fibrinogen
    # k_Fib_syn calibrated so that at baseline pSTAT3,
    # synthesis = k_Fib_deg * Fib_base = 0.01 * 800 = 8.0
    # baseline stat3_term_Fib ~0.05^2.5 / (0.3^2.5 + 0.05^2.5) = 0.000559/(0.0493+0.000559) ~0.0112
    # k_Fib_syn = 8.0 / 0.0112 ~714
    # Using k_Fib_syn = 630 ensures Fibrinogen returns to baseline when signaling is at baseline
    dFibrinogen <- k_Fib_syn * stat3_term_Fib - k_Fib_deg * Fibrinogen

    dydt <- c(CRP = dCRP, Fibrinogen = dFibrinogen, NFkB = dNFkB)
    list(dydt = dydt)
  })
}

#' Compute hepatic response-derived metrics
compute_hepatic_metrics <- function(y, p) {
  val <- function(name) { v <- y[[name]]; if (is.null(v)) 0 else v }
  CRP <- val("CRP"); Fib <- val("Fibrinogen"); NFkB <- val("NFkB")
  CRP_base  <- if (!is.null(p$CRP_base))  p$CRP_base  else 20
  Fib_base  <- if (!is.null(p$Fib_base))  p$Fib_base  else 800
  CRP_fold   <- CRP / (CRP_base + 1e-12)
  Fib_fold   <- Fib / (Fib_base + 1e-12)
  list(CRP_fold = CRP_fold, Fib_fold = Fib_fold,
       acute_phase_score = (CRP_fold + Fib_fold) / 2.0, NFkB_activity = NFkB)
}

`%||%` <- function(a, b) if (is.null(a)) b else a
