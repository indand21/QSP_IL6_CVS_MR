# IL-6 pathway inhibition and cardiovascular risk: a QSP model with genetic context

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](LICENSE)

Code, processed summary-level data and simulation outputs for a quantitative systems pharmacology (QSP) model of interleukin-6 (IL-6) pathway inhibition, a parallel Mendelian randomization (MR) analysis of the IL-6 receptor, and a comparison of the model with independent clinical trials.

## What the study does

The study has a genetic arm and a modeling arm that address the same drug target with different kinds of evidence. The genetic estimates were not used to set any model parameter.

- **Genetic arm.** Three cis-pQTL variants for circulating IL-6 receptor protein (rs11265611, rs3766924 and rs72700223, from Sun et al. 2018) serve as instruments for eight outcomes: coronary artery disease, heart failure, any stroke, ischemic stroke, LDL cholesterol, HDL cholesterol, triglycerides and bacterial infection. The primary estimate is inverse-variance weighted (IVW), with MR-Egger, weighted median and mode estimators, Cochran's Q and Steiger directionality checks.
- **Modeling arm.** A system of 23 ordinary differential equations in six modules (antibody disposition with target-mediated drug disposition, classical and trans IL-6 signaling, the hepatic acute-phase response, hepatic lipid handling, arterial plaque and a cardiovascular event hazard; 92 parameters) represents tocilizumab, ziltivekimab and sgp130Fc. The CRP response is calibrated to the intravenous tocilizumab arm of SUMMACTA (NCT01194414). The calibrated model is then used for two-year dose, schedule and drug-class simulations, a ten-subject virtual cohort and Morris sensitivity screening.
- **Independent comparison.** Without refitting, the model is compared with a single-dose tocilizumab study (Paccaly et al. 2021), the week-12 lipid results of MEASURE and the cardiovascular outcome results of ZEUS.

## Main results

| Analysis | Result |
|---|---|
| MR, coronary artery disease | OR 0.946 (95% CI 0.901–0.993), P = 0.026; nominal against the threshold of 0.0071 |
| MR, heart failure | OR 0.978 (95% CI 0.961–0.995), P = 0.013; nominal |
| CRP calibration, SUMMACTA intravenous arm | Reductions of 84.8% and 84.9% at weeks 4 and 24 (observed 80.2% and 91.4%); RMSE 4.45 percentage points at four withheld visits |
| Two-year simulations | CRP AUC suppression saturates near 83% at 8 mg/kg every four weeks and is similar for the three drug classes |
| Independent comparisons | Timing of the CRP nadir reproduced (14.4 versus 14 days); neutrophil lowering greatly overestimated; LDL rise not reproduced; predicted ziltivekimab benefit (−1.90 percentage points at two years) not seen in ZEUS (HR 0.99, 95% CI 0.88–1.11) |

The model is supported for relative CRP dynamics only. Its event, neutrophil and lipid outputs need further data and development before quantitative use. [PROJECT_STATUS.md](PROJECT_STATUS.md) records the data provenance, the audit of every MR input and the full set of checks.

## Repository layout

```text
qsp_model/        ODE modules, parameter values (qsp_config.R) and simulation runner (qsp_main.R)
mr_analysis/      instrument selection, harmonization, MR estimation, Steiger filtering and source audits
integration/      CRP calibration, Morris and Sobol sensitivity analysis, exploratory MR-to-parameter mapping
simulation/       dose response, virtual cohort, drug-class comparison, safety outputs and two-year report
validation/       SUMMACTA comparison, independent clinical comparisons and audit report
tests/            testthat suite
data/processed/   IL-6R instruments, harmonized variant-outcome data, outcome GWAS rows for the instruments
                  and digitized SUMMACTA CRP values
output/           fitted parameters, MR results, simulation outputs and summary tables (CSV and RDS)
figures/          figures written by the scripts
run_*.R           entry points
```

`integration/mr_qsp_mapping.R`, used by `run_full_study.R`, is an exploratory mapping of MR estimates to model parameters. The reported results do not use it.

## Requirements

R 4.2 or later. The results were produced with R 4.4.3, deSolve 1.42, TwoSampleMR 0.7.14, ieugwasr 1.2.1, data.table 1.17.8, sensitivity 1.30.1, lhs 1.2.0 and testthat 3.2.3 (see `output/computational_environment.txt`).

```r
install.packages(c("deSolve", "data.table", "dplyr", "tidyr", "purrr", "stringr", "ggplot2", "scales",
                   "sensitivity", "lhs", "pracma", "future", "future.apply", "logger", "testthat"))
install.packages(c("TwoSampleMR", "ieugwasr"),
                 repos = c("https://mrcieu.r-universe.dev", "https://cloud.r-project.org"))
```

`requirements.txt` lists the full set, including optional packages (`coloc`, `MVMR`, `rstan`, `cmdstanr`). The two Python scripts in `mr_analysis/` need Python 3 and `requests`. A `Dockerfile` based on `rocker/verse` is included.

## Reproducing the results

Run everything from the repository root. The saved outputs in `output/` allow each step to be run on its own.

```r
source("mr_analysis/reproduce_ischemic_stroke.R")  # ischemic-stroke estimate from the bundled rows; combined MR tables and figures
source("run_validation.R")                         # comparison with SUMMACTA before calibration
source("run_bayesian_calibration.R")               # CRP calibration; writes output/calibrated_parameters.rds
source("run_chronic_study.R")                      # two-year simulations, summary tables and figures
```

```sh
Rscript integration/chronic_morris.R        # Morris screening: 16 parameters, 8 trajectories
Rscript validation/external_benchmarks.R    # single-dose study, MEASURE and ZEUS comparisons
Rscript mr_analysis/audit_study_sources.R   # checks MR inputs against the original outcome rows
Rscript validation/report_audit.R           # checks rankings and comparisons; draws the Morris figure
Rscript -e "testthat::test_dir('tests', reporter = 'summary')"
```

Running the MR pipeline from scratch (`run_mr_pipeline.R`) or refreshing the primary lipid rows (`Rscript mr_analysis/audit_study_sources.R --refresh-lipids`) queries the IEU OpenGWAS API and needs a token. Put `OPENGWAS_JWT=<your token>` in a `.Renviron` file in the repository root or your home directory. `.Renviron` is listed in `.gitignore`; do not commit it. The Python scripts in `mr_analysis/` re-download the GWAS Catalog and GLGC rows used for the audit.

## Data sources

All data are published summary-level genetic statistics or published aggregate trial results. No individual-level data were used.

| Data | Source |
|---|---|
| IL-6R cis-pQTLs | Sun et al. 2018, plasma proteome (OpenGWAS prot-a-1540) |
| Coronary artery disease | CARDIoGRAMplusC4D (Nikpay et al. 2015) |
| Heart failure | HERMES (Shah et al. 2020) |
| Any stroke and ischemic stroke | MEGASTROKE (Malik et al. 2018) |
| LDL, HDL and triglycerides | UK Biobank (Richardson et al. 2020; OpenGWAS ieu-b-110, ieu-b-109, ieu-b-111); GLGC 2021 European release as a sensitivity analysis |
| Bacterial infection | UK Biobank (Dönertaş et al. 2021) |
| Clinical data | SUMMACTA, a single-dose tocilizumab study, MEASURE and ZEUS, as published |

## Citation

Citation details will be added when the accompanying article is published.

## License

MIT. See [LICENSE](LICENSE).
