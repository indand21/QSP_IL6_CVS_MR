# Independent, fixed-parameter comparisons. No external observations are used for fitting.
source("qsp_model/qsp_config.R")
source("qsp_model/qsp_main.R")
par0 <- readRDS("output/calibrated_parameters.rds")
stopifnot(identical(par0,readRDS("output/bayesian_calibration.rds")$calibrated_params))
qsp_config$parameters <- par0
nom <- readRDS("output/modality_comparison.rds")$individual_results
tc <- nom$tocilizumab$results
pl <- nom$placebo$results
stopifnot(tc$time[1]==0,tail(tc$time,1)==17520)
# Trial 1309/Study 6R88-RA-1309: one dose on elapsed day 0, followed through elapsed day 42.
qsp_config$time$sparse_step <- 3
single <- function(dose) run_qsp_simulation(if(dose>0) "tocilizumab" else NULL,dose,
                                             "Q4W",n_doses=if(dose>0) 1L else 0L,
                                             t_end=42*24,parameters=par0,verbose=FALSE)$results
s <- single(8)
control <- single(0)
convert <- 0.115  # nM to mg/L using the project CRP pentamer convention
anc0 <- 4.5
signal <- function(d) d$CIS_complex + d$TS_complex
anc_time <- anc0 * signal(s)/signal(control)
# The time-varying analog below is distinct from the existing ratio-of-means chronic ANC proxy.
qsp_config$time$sparse_step <- 24
zeus <- run_qsp_simulation("ziltivekimab",15/70,"QM",n_doses=24,t_end=17520,
                           parameters=par0,verbose=FALSE)
stopifnot(length(zeus$dosing_times)==24,all(diff(zeus$dosing_times)==730))
# Both runs share the same initial conditions and parameters. Untreated ODE has no dosing events.
z <- zeus$results
arm_risk <- function(d) 100*tail(d$MACE_cumulative,1)
week12 <- function(d,var) 100*(d[[var]][d$time==2016]/d[[var]][1]-1)
measurement <- function(study,endpoint,unit,observed,model,source,definition) {
  data.frame(study,endpoint,unit,observed,model,error_model_minus_observed=model-observed,source,definition)
}
study <- "Single-dose IV tocilizumab 8 mg/kg, RA"
src1 <- "https://pmc.ncbi.nlm.nih.gov/articles/PMC7754484/#tbl2"
src2 <- "https://pmc.ncbi.nlm.nih.gov/articles/PMC4392313/"
src3 <- "https://doi.org/10.1056/NEJMoa2612126"
single_row <- function(e,u,o,p,d) measurement(study,e,u,o,p,src1,d)
lipid_row <- function(e,o,p) measurement("MEASURE, week 12",e,"percent change from baseline",o,p,src2,
  "Original Table 2 median within-arm paired changes; model is one nominal participant")
zep <- "ZEUS, 15 mg subcutaneous monthly"
zrow <- function(e,o,p) measurement(zep,e,"percent risk at month 24",o,p,src3,
  "Approximate plot readings from investigator slide 9; model assumes 70 kg, 730-hour months; off-population check")
bench <- rbind(
  single_row("CRP baseline","mg/L",12.39,convert*s$CRP[1],"Observed group mean, Table 2"),
  single_row("CRP nadir","mg/L",0.37,convert*min(s$CRP),"Observed mean individual nadir, model grid every 3 hours"),
  single_row("CRP reduction from baseline to nadir","percent",100*(1-0.37/12.39),100*(1-min(s$CRP)/s$CRP[1]),"Observed ratio of group means"),
  single_row("Time to CRP nadir","elapsed days",14,s$time[which.min(s$CRP)]/24,"Observed median time, dosing on day zero"),
  single_row("ANC baseline","10^9/L",4.52,anc_time[1],"Observed mean baseline; pointwise signaling ratio"),
  single_row("ANC nadir","10^9/L",1.64,min(anc_time),"Observed mean individual nadir; exploratory pointwise extension of signaling proxy"),
  single_row("Time to ANC nadir","elapsed days",2,s$time[which.min(anc_time)]/24,"Observed median time; exploratory pointwise extension"),
  lipid_row("LDL, tocilizumab plus MTX",10.6,week12(tc,"LDL")),
  lipid_row("LDL, placebo plus MTX",-1.9,week12(pl,"LDL")),
  lipid_row("HDL, tocilizumab plus MTX",3.1,week12(tc,"HDL")),
  lipid_row("HDL, placebo plus MTX",2.4,week12(pl,"HDL")),
  zrow("MACE, ziltivekimab",12.3,arm_risk(z)),
  zrow("MACE, placebo",11.7,arm_risk(pl)),
  measurement(zep,"MACE, treated minus placebo","percentage points at month 24",0.6,arm_risk(z)-arm_risk(pl),
              src3,"Difference of approximate plot readings; resolution about 0.1-0.2 percentage points")
)
stopifnot(all(is.finite(bench$model)))
write.csv(bench,"output/external_benchmarks.csv",row.names=FALSE)
# Distinguish a different initial concentration from a different rate of CRP production.
observed0 <- 22.2
ratio <- observed0/(convert*tc$CRP[1])
ic <- qsp_config$initial_conditions
ic$CRP <- ic$CRP*ratio
scaled <- par0
scaled$k_CRP_syn <- par0$k_CRP_syn*ratio
short_run <- function(par,dose) run_qsp_simulation(if(dose>0) "tocilizumab" else NULL,dose,"Q4W",
  n_doses=if(dose>0) 6 else 0,t_end=4032,parameters=par,initial_conditions=ic,verbose=FALSE)$results
take <- function(d,scenario,arm) {
  i <- match(c(0,672,4032),d$time)
  data.frame(scenario,arm,week=c(0,4,24),crp_mg_l=convert*d$CRP[i],reduction_pct=100*(1-d$CRP[i]/d$CRP[1]))
}
diagnostics <- rbind(take(tc,"frozen","tocilizumab"),take(pl,"frozen","untreated"),
                     take(short_run(par0,8),"initial CRP only","tocilizumab"),
                     take(short_run(par0,0),"initial CRP only","untreated"),
                     take(short_run(scaled,8),"initial CRP and synthesis scaled","tocilizumab"),
                     take(short_run(scaled,0),"initial CRP and synthesis scaled","untreated"))
write.csv(diagnostics,"output/crp_baseline_diagnostics.csv",row.names=FALSE)
print(bench[,c("endpoint","observed","model")],row.names=FALSE)
