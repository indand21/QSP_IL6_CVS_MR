#' QSP Model Configuration
#'
#' Default parameters, initial conditions, and time spans for the
#' IL6R-targeted cardiovascular QSP model.
#'
#' @details
#' The QSP model consists of four coupled modules:
#'   1. **PK/PD**: 2-compartment mAb PK with TMDD for drug-receptor binding
#'   2. **IL-6 Signaling**: Classical (cis) vs trans-signaling, JAK/STAT3, SOCS3
#'   3. **Hepatic Response**: CRP, fibrinogen production/clearance
#'   4. **Vascular Plaque**: Macrophage recruitment, foam cell formation
#'
#' All parameters are based on literature values where available.
#' Units follow standard QSP conventions (nM, hours, cells/uL).
#'
#' @export
#' @examples
#' source("qsp_model/qsp_config.R")
#' print(qsp_config$parameters)

# ==============================================================================
# QSP Model Configuration
# ==============================================================================

qsp_config <- list()

# ---- Time Span ----
# Simulation: 0 to 168 hours (7 days) for single dose; extended for chronic
qsp_config$time <- list(
  t_start = 0,
  t_end   = 168,       # hours (7 days)
  n_steps = 1000,      # output points
  # Extended simulation for steady-state (e.g., Q4W dosing)
  t_end_chronic = 17520,  # 2 years (was 84 days)
  sparse_output = TRUE,   # Save state every 24h instead of every timestep
  sparse_step   = 24      # Output interval in hours when sparse_output=TRUE
)

# ---- Model Parameters ----
#
# Parameter naming convention:
#   k_X_Y: rate constant from X to Y
#   V_X:   volume of compartment X
#   CL_X:  clearance of X
#   K_X:   Michaelis constant / dissociation constant
#
# Units:
#   Concentrations: nM (unless specified)
#   Rates: 1/hr
#   Volumes: L
#   Clearances: L/hr

qsp_config$parameters <- list(

  # ========== PK Parameters (2-compartment mAb) ==========
  V_c       = 3.0,       # Central volume (L) — typical for mAb
  V_p       = 2.5,       # Peripheral volume (L)
  CL        = 0.015,     # Linear clearance (L/hr) — ~0.36 L/day
  Q_dist    = 0.01,      # Inter-compartmental clearance (L/hr)

  # ========== TMDD Parameters (Target-Mediated Drug Disposition) ==========
  k_on      = 0.05,      # Association rate (1/nM/hr) — tocilizumab ~2e7 M-1s-1
  k_off     = 0.005,     # Dissociation rate (1/hr) — Kd ~0.1 nM
  k_int     = 0.01,      # Internalization rate of drug-receptor complex (1/hr)
  k_syn_R   = 0.25,      # Receptor synthesis rate (nM/hr) — balances degradation + shedding at Free_R ~1 nM
  k_deg_R   = 0.05,      # Receptor degradation rate (1/hr) — t1/2 ~14 hr
  R_0       = 1.0,       # Baseline receptor concentration (nM) — mIL6R on hepatocytes

  # ========== IL-6 Signaling Parameters ==========
  # IL-6 baseline
  IL6_base  = 0.01,      # Baseline IL-6 concentration (nM) — ~5 pg/mL

  # Classical signaling (IL-6 + mIL6R + gp130)
  k_on_cis  = 0.1,       # IL-6 + mIL6R association (1/nM/hr)
  k_off_cis = 0.5,       # IL-6 + mIL6R dissociation (1/hr)
  k_on_gp   = 0.05,      # IL6R:IL6 + gp130 association (1/nM/hr)
  k_off_gp  = 0.1,       # gp130 dissociation (1/hr)

  # Trans-signaling (IL-6 + sIL6R + gp130)
  k_on_ts   = 0.08,      # IL-6 + sIL6R association (1/nM/hr)
  k_off_ts  = 0.3,       # IL-6 + sIL6R dissociation (1/hr)
  sIL6R_base = 5.0,      # Baseline soluble IL6R (nM) — ~200 ng/mL

  # JAK/STAT3 activation
  k_stat3_act = 0.3,     # STAT3 activation rate by receptor complex (1/hr) — calibrated for pSTAT3 SS near baseline
  k_stat3_deact = 0.3,   # STAT3 deactivation rate (1/hr)
  k_stat3_base = 0.005,    # Basal pSTAT3 production (1/hr) - calibrated for SS near 0.05
  gp130       = 10.0,      # gp130 surface density (nM)
  k_deg_sIL6R = 0.04,      # sIL6R degradation rate (1/hr)
  k_IL6_prod  = 0.0005,    # IL-6 production rate (nM/hr)
  k_IL6_clear = 0.1,       # IL-6 clearance rate (1/hr)
  # pSTAT3_base removed — dead parameter; use k_stat3_base = 0.015 instead
  n_CRP         = 1.0,       # Hill coefficient for CRP induction
  n_Fib         = 2.5,       # Hill coefficient for fibrinogen induction
  alpha_NFkB_CRP = 0.5,      # NF-kB co-activation strength for CRP
  K_NFkB_CRP     = 0.3,      # NF-kB half-max for co-activation

  # SOCS3 negative feedback
  k_socs3_syn = 0.2,     # SOCS3 synthesis rate (1/hr) — induced by pSTAT3
  k_socs3_deg = 0.1,     # SOCS3 degradation rate (1/hr) — t1/2 ~7 hr
  K_socs3_inhibit = 1.0, # SOCS3 inhibition constant (nM)

  # Shedding of mIL6R to sIL6R (ADAM17-mediated)
  k_shed      = 0.20,    # Shedding rate (1/hr) — balances sIL6R baseline near 5 nM
  ADAM17_base = 1.0,     # Baseline ADAM17 activity (arb. units)

  # ========== Hepatic Response Parameters ==========
  # CRP
  CRP_base  = 20,        # Baseline CRP (nM) — ~2 mg/L
  k_CRP_syn = 11.2,      # CRP synthesis rate (nM/hr) — calibrated for first-order clearance steady state
  k_CRP_deg = 0.03,      # CRP degradation rate (1/hr) — t1/2 ~19 hr
  K_STAT3_CRP = 1.0,     # STAT3 EC50 for CRP induction (nM) — recalibrated

  # Fibrinogen
  Fib_base  = 800,       # Baseline fibrinogen (nM) — ~300 mg/dL
  k_Fib_syn = 630.0,     # Fibrinogen synthesis rate (nM/hr) — calibrated for first-order clearance steady state
  k_Fib_deg = 0.01,      # Fibrinogen degradation rate (1/hr) — t1/2 ~4 days
  K_STAT3_Fib = 0.3,     # STAT3 EC50 for fibrinogen induction

  # NF-kB activation (from vascular inflammation)
  NFkB_base = 0.15,      # Baseline NF-kB activity (arb. units) — set to SS to prevent drift
  k_NFkB_act = 0.3,      # NF-kB activation rate (1/hr)
  k_NFkB_deg = 0.2,      # NF-kB degradation rate (1/hr)

  # ========== Vascular Plaque Parameters ==========
  # Macrophages
  Mac_base = 100,        # Baseline plaque macrophages (cells/arb. volume)
  k_Mac_recruit = 1.28,  # Monocyte recruitment rate (1/hr) — calibrated for chronic SS

  # Foam cells
  k_Foam_form = 0.0105,    # Foam cell formation rate (1/hr) — calibrated for chronic SS
  k_Foam_clear = 0.03,  # Foam cell clearance rate (1/hr) — calibrated for chronic SS

  # Plaque vulnerability index
  # Computed as: (foam_cells + necrotic_core) / (fibrous_cap + smooth_muscle)
  # Parameters for necrotic core and fibrous cap dynamics
  k_Necro_form = 0.002,  # Necrotic core formation rate (1/hr)
  k_Fibro_form = 0.0043,   # Fibrous cap formation rate (1/hr) — calibrated for chronic SS

  # Plaque recruitment sensitivity
  K_MCP1_recruit = 0.5,     # MCP-1 half-max for recruitment (nM)
  K_IL6_recruit  = 0.3,     # IL-6 half-max for recruitment (nM)
  K_NFkB_recruit = 0.2,     # NF-kB half-max for recruitment
  k_Mac_apoptosis  = 0.002, # Macrophage apoptosis rate (1/hr)
  k_Foam_apoptosis = 0.005, # Foam cell apoptosis rate (1/hr)
  k_efferocytosis  = 0.028, # Efferocytosis clearance rate (1/hr) — calibrated for chronic SS
  oxLDL_baseline = 1.0,     # Baseline oxLDL drive (arb. units)
  K_oxLDL_foam   = 0.5,     # oxLDL half-max for foam cell formation
  k_cap_degrade  = 0.005,   # Fibrous cap degradation rate (1/hr)
  K_SMC_cap      = 50.0,    # SMC half-max for cap formation
  Mac_max        = 500.0,   # Maximum macrophage carrying capacity

  # ========== Hepatic Lipid Metabolism Parameters ==========
  PCSK9_base        = 1.0,     # Baseline PCSK9 (nM) ~ 100 ng/mL
  k_PCSK9_syn_base  = 0.05,    # Basal PCSK9 synthesis (nM/hr)
  k_PCSK9_syn_max   = 0.45,    # Max inducible PCSK9 synthesis (nM/hr)
  k_PCSK9_deg       = 0.5,     # PCSK9 degradation (1/hr) t1/2 ~1.4 hr
  K_STAT3_PCSK9     = 0.05,    # pSTAT3 IC50 for PCSK9 suppression (nM)
  n_STAT3_PCSK9     = 2.0,     # Hill coefficient for STAT3→PCSK9
  alpha_PCSK9_receptor = 0.5,  # PCSK9 efficacy in receptor degradation

  LDL_base          = 100,     # Baseline LDL (mg/dL)
  k_LDL_prod        = 0.5,     # LDL production rate (mg/dL/hr)
  k_LDL_clear_base  = 0.005,   # Baseline LDL clearance (1/hr)

  HDL_base          = 50,      # Baseline HDL (mg/dL)
  k_HDL_prod        = 0.234,    # HDL production rate (calibrated for steady state at baseline) (mg/dL/hr)
  k_HDL_deg         = 0.005,   # HDL clearance (1/hr)

  # ========== MACE Endpoint Parameters ==========
  h0_MACE           = 5.14e-6,  # Baseline MACE hazard (1/hr) = 4.5%/year
  beta_plaque_MACE  = 0.69,    # logHR per log-fold vulnerability
  beta_crp_MACE     = 0.40,    # logHR per log-fold CRP (positive: higher CRP → higher risk)
  beta_ldl_MACE     = 0.49,    # logHR per fractional LDL increase
  vuln_baseline     = 0.333,   # Baseline vulnerability index — matches (Mac+Necro)/(Fib+Fib/2) at IC

  # ========== Drug Effect Parameters ==========
  # Tocilizumab (anti-IL6R)
  IC50_TCZ  = 0.5,       # IC50 for IL6R occupancy (nM)
  Emax_TCZ  = 0.95,      # Maximum efficacy (fraction)
  TCZ_cis_inhibit_factor = 1.0,   # Tocilizumab effect on classical signaling
  TCZ_trans_inhibit_factor = 0.3, # Tocilizumab effect on trans-signaling

  # Ziltivekimab (anti-IL-6)
  IC50_ZIL  = 0.1,       # IC50 for IL-6 binding (nM)
  Emax_ZIL  = 0.98,
  ZIL_cis_inhibit_factor = 1.0,
  ZIL_trans_inhibit_factor = 1.0,

  # sgp130Fc (trans-signaling inhibitor)
  IC50_SGP  = 1.0,       # IC50 for IL-6:sIL6R complex (nM)
  Emax_SGP  = 0.90,
  SGP_cis_inhibit_factor = 0.0,
  SGP_trans_inhibit_factor = 1.0
)

# ---- Initial Conditions ----
# States are named to match the ODE system in qsp_main.R
# IMPORTANT: In deSolve, initial conditions are set via the state vector
# passed to ode(), not as model parameters.

qsp_config$initial_conditions <- list(
  # PK states
  Drug_central  = 0,      # Drug in central compartment (nM)
  Drug_periph   = 0,      # Drug in peripheral compartment (nM)
  Free_R        = 1.0,    # Free membrane IL6R (nM)
  Drug_R_complex = 0,     # Drug-receptor complex (nM)

  # IL-6 signaling states
  IL6_free      = 0.01,   # Free IL-6 (nM)
  IL6_mIL6R     = 0.001,  # IL-6:mIL6R complex (nM)
  IL6_sIL6R     = 0.005,  # IL-6:sIL6R complex (nM)
  CIS_complex   = 0.001,  # Full classical signaling complex (nM)
  TS_complex    = 0.005,  # Full trans-signaling complex (nM)
  pSTAT3        = 0.05,   # Phosphorylated STAT3 (nM)
  SOCS3         = 0.1,    # SOCS3 protein (nM) — steady with pSTAT3 near 0.05
  sIL6R         = 5.0,    # Soluble IL6R (nM)

  # Hepatic response states
  CRP           = 20,     # CRP (nM)
  Fibrinogen    = 800,    # Fibrinogen (nM)
  NFkB          = 0.225,  # NF-kB activity (arb.) — SS = k_NFkB_act/k_NFkB_deg * NFkB_base

  # Hepatic lipid states
  PCSK9         = 0.55,   # PCSK9 protein (nM) — calibrated for steady state at baseline
  LDL           = 100,    # LDL cholesterol (mg/dL)
  HDL           = 50,     # HDL cholesterol (mg/dL)

  # MACE endpoint state
  MACE_cumulative = 0,    # Cumulative MACE probability (0-1)

  # Vascular plaque states
  Macrophages   = 100,    # Plaque macrophages
  Foam_cells    = 20,     # Foam cells
  Necrotic_core = 5,      # Necrotic core area (arb. units)
  Fibrous_cap   = 50      # Fibrous cap thickness (arb. units)
)

# ---- Dosing Regimens ----
qsp_config$dosing <- list(
  tocilizumab = list(
    dose_mg     = 8,           # mg/kg (typical RA dose)
    dose_nM     = 54,          # Converted: 8 mg/kg ~ 54 nM (for 70 kg, Vc=3L)
    route       = "iv",        # IV bolus or infusion
    frequency   = "Q4W",       # Every 4 weeks
    bioavail    = 1.0          # IV bioavailability
  ),
  ziltivekimab = list(
    dose_mg     = 0.75,        # mg (CANTOS-equivalent dose)
    dose_nM     = 5,           # nM
    route       = "sc",
    frequency   = "Q4W",
    bioavail    = 0.7          # SC bioavailability
  ),
  sgp130Fc = list(
    dose_mg     = 10,          # mg (hypothetical)
    dose_nM     = 67,          # nM
    route       = "iv",
    frequency   = "Q4W",
    bioavail    = 1.0
  )
)

# ---- Virtual Cohort Parameter Distributions ----
# Used for virtual population simulation
qsp_config$vpop <- list(
  n_subjects = 1000,
  distributions = list(
    # Log-normal for PK parameters
    CL       = list(dist = "lnorm", meanlog = log(0.015), sdlog = 0.3),
    V_c      = list(dist = "lnorm", meanlog = log(3.0),  sdlog = 0.15),
    V_p      = list(dist = "lnorm", meanlog = log(2.5),  sdlog = 0.15),
    Q_dist   = list(dist = "lnorm", meanlog = log(0.01), sdlog = 0.2),
    # TMDD parameters
    k_syn_R  = list(dist = "lnorm", meanlog = log(0.25), sdlog = 0.2),
    k_deg_R  = list(dist = "lnorm", meanlog = log(0.05), sdlog = 0.2),
    R_0      = list(dist = "lnorm", meanlog = log(1.0),  sdlog = 0.3),
    # Normal for physiological parameters
    IL6_base = list(dist = "norm",  mean = 0.01, sd = 0.005),
    sIL6R_base = list(dist = "norm", mean = 5.0, sd = 1.5),
    CRP_base = list(dist = "lnorm", meanlog = log(20),   sdlog = 0.5),
    # Signaling
    k_stat3_act = list(dist = "lnorm", meanlog = log(6.5), sdlog = 0.2),
    k_stat3_deact = list(dist = "lnorm", meanlog = log(0.3), sdlog = 0.2),
    # Hepatic
    k_CRP_syn = list(dist = "lnorm", meanlog = log(11.2), sdlog = 0.3),
    k_CRP_deg = list(dist = "lnorm", meanlog = log(0.03), sdlog = 0.2),
    NFkB_base = list(dist = "norm", mean = 0.15, sd = 0.05),
    # Plaque
    k_Mac_recruit = list(dist = "lnorm", meanlog = log(1.28), sdlog = 0.3),
    k_Mac_apoptosis = list(dist = "lnorm", meanlog = log(0.002), sdlog = 0.5),
    k_Foam_form = list(dist = "lnorm", meanlog = log(0.0105), sdlog = 0.3),
    k_Foam_clear = list(dist = "lnorm", meanlog = log(0.03), sdlog = 0.3),
    # Drug response
    Emax_TCZ = list(dist = "beta",  shape1 = 20, shape2 = 1)
  )
)

# ---- Output settings ----
qsp_config$output <- list(
  save_plots = TRUE,
  plot_dpi   = 300
)

message("QSP model configuration loaded successfully.")
message(sprintf("  Parameters: %d", length(qsp_config$parameters)))
message(sprintf("  States: %d", length(qsp_config$initial_conditions)))
