# Project status as of 8 December 2026

## Clinical comparison

SUMMACTA (NCT01194414) enrolled patients with rheumatoid arthritis and compared tocilizumab 162 mg subcutaneously every week with 8 mg/kg intravenously every four weeks on background DMARDs. The model comparison uses the intravenous arm. The earlier trial download in `output/clinical_trial_v2.rds` is focuSSced (NCT02453256), a systemic sclerosis study. Its CRP data and the historical fit using those targets have been superseded. [SUMMACTA primary report](https://pmc.ncbi.nlm.nih.gov/articles/PMC3888614/) · [focuSSced registry](https://clinicaltrials.gov/study/NCT02453256)

The authors provide the IV-arm mean CRP trajectory in supplemental figure 6, page 13. The digitized triangle centers at four-week intervals are recorded to approximately 0.01 mg/dL in `data/processed/summacta_iv_crp.csv`. At 144 dpi the plotted origin was y = 873.5 pixels and 3 mg/dL was y = 410. The center y coordinates used were approximately 530, 806, 830, 838, 841, 837 and 844 pixels at weeks 0, 4, 8, 12, 16, 20 and 24. The conversion to mg/L multiplies by ten. Each series uses its own treatment baseline for percentage reductions. [Original supplemental figure](https://pmc-oa-opendata.s3.amazonaws.com/PMC3888614.1/annrheumdis-2013-203523-s1.pdf#page=13)

| Week | Trial mean CRP (mg/L) | Observed reduction | Before calibration | After calibration |
|---|---:|---:|---:|---:|
| 4 | 4.4 | 80.2% | 57.7% | 84.8% |
| 24 | 1.9 | 91.4% | 59.1% | 84.9% |

The default backend selected one of seven parameter combinations by penalized fit to weeks 4 and 24, with a common assumed residual scale of five percentage points. The selected values are `k_stat3_base = 0.002`, `TCZ_trans_inhibit_factor = 1`, and `Emax_TCZ = 0.99`. RMSE was 5.68 percentage points on the fitted visits and 4.45 across weeks 8, 12, 16 and 20 from the same trial. The model plateaus early. Its modeled baseline CRP is 2.3 mg/L versus approximately 22.2 mg/L in the trial. The percentage comparison does not establish an absolute concentration fit or cardiovascular outcome validity. Lognormal draws around the selected parameters have assumed dispersions.

## Ischemic-stroke reproduction

The formerly configured accession GCST005839 belongs to a depression GWAS. The old local ischemic-stroke beta and SE vectors exactly matched the deterministic placeholder generator for all three instruments. This establishes the source of the historical IVW P value of 8.57 × 10⁻¹⁰. An earlier reported P = 0.35 also failed to reproduce. [Former GWAS Catalog deposit](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST005001-GCST006000/GCST005839/)

The analysis uses the European MEGASTROKE **any ischemic stroke** file `MEGASTROKE.2.AIS.EUR.out` in GCST006908, with 34,217 cases and 406,111 controls. The source file was 360,531,680 bytes and its SHA-256 was `17a868a9404d794b048a9453d9d50dd438d06610e992c31bfe69df036bbd06d3`. The project retains the original header and all three matching rows in `data/processed/GCST006908_IL6R_instruments.tsv`. The saved exposure effects come from prot-a-1540. The original effect alleles agree for rs11265611, rs3766924 and rs72700223. The corrected per-unit IL6R protein IVW OR is **0.982 (95% CI 0.960–1.005), P = 0.127**. An independent inverse-variance-weighted regression reproduced the coefficient and SE. Cochran Q was 0.311 (2 df, P = 0.856). [Source GWAS deposit](https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006908/)

The combined tables contain eight outcomes and five methods each. Original sources confirmed the alleles, effect estimates and standard errors for all 24 instrument–outcome pairs. Recalculation from those rows reproduced all eight primary IVW estimates.

## Reproduce from the project root

```r
source("mr_analysis/reproduce_ischemic_stroke.R")
source("run_validation.R")
source("run_bayesian_calibration.R")
source("run_chronic_study.R")
testthat::test_dir("tests", reporter = "summary")
```

The stroke reproduction used TwoSampleMR 0.7.14, installed in a temporary R 4.4 library for this review. The other seven outputs must already exist to rebuild the combined tables. The validation script produces the unfitted comparison. The calibration script produces the two fitting rows in `output/calibration_predictions.csv` and the full visit table in `output/calibrated_crp_comparison.csv`. The full MR, QSP and integration test suite passed with TwoSampleMR available, including the formerly skipped estimation test and the new allele-orientation regression test.

## Two-year simulations

The chronic pipeline used all 92 saved SUMMACTA parameters, 23 model states and 730 days. Six tocilizumab doses on two schedules gave 12 complete runs. The last dose at day 728 was included on both schedules. Pre-dose occupancy uses the concentration at that time. Ten treated virtual subjects and their ten matched untreated counterparts used 20 sampled parameters and seed 20260509.

| Simulated arm | CRP AUC reduction vs untreated | Two-year MACE probability | Risk ratio vs untreated |
|---|---:|---:|---:|
| Untreated | 0.00% | 9.57% | 1.000 |
| Tocilizumab | 83.24% | 5.55% | 0.580 |
| Ziltivekimab | 83.16% | 5.56% | 0.581 |
| sgp130Fc | 82.76% | 5.61% | 0.586 |

The nominal active arms used a hypothetical common dose of 8 mg/kg every four weeks. The ten paired subjects had a median 82.42% reduction in CRP AUC (range 78.57–88.75%). All ten had a treated CRP nadir more than 50% below their own initial CRP. This is a descriptive parameter sample.

The treated trajectories spent 99.73–99.81% of simulated time below pSTAT3 of 0.01, compared with 0% untreated. The signaling-based neutrophil proxy fell from 4.50 untreated to 0.005–0.028 × 10⁹/L. These extreme proxies have no calibration to observed blood counts or infection incidence. Untreated LDL fell 18.63% from its initial value. Cardiovascular probabilities depend on the specified CRP, plaque and LDL hazard equation.

The reporting script checks two-year trajectories against the source fit at weeks 4 and 24, checks dose schedules, recomputes matched CRP AUC and pre-dose occupancy, compares duplicate nominal tocilizumab runs and integrates each modality’s reconstructed event hazard. Results are in [the dose table](output/dose_response_summary.csv), [the subject table](output/virtual_cohort_summary.csv), [the modality table](output/modality_summary.csv), [the MACE table](output/chronic_mace.csv) and [the safety table](output/safety_summary.csv).

## Computational audit completed on 8 December 2026

**Sensitivity.** Eight Morris trajectories varied 16 parameters around the SUMMACTA fit. All 136 treated and untreated pairs reached day 730. Basal STAT3 production ranked first for cumulative CRP reduction, macrophage recruitment for the change in MACE risk, and maximal tocilizumab effect for the signaling-based neutrophil proxy. Independent reconstruction from consecutive simulated rows checked all 384 signed elementary effects. [Full rankings](output/chronic_morris_summary.csv) and [raw trajectories](output/chronic_morris_runs.csv)

**Genetics.** We aligned the original alleles and independently reproduced the IVW coefficients and standard errors for all eight primary outcomes. The cached any-stroke effects match the multiancestry file (OR 0.992, P = 0.377) despite a European sample-size label in the cached harmonized object. The European-only file gave OR 0.984 (P = 0.140). Bacterial infection is a UK Biobank linear-scale coefficient. The primary lipid study is Richardson et al. in UK Biobank. Authenticated OpenGWAS queries returned all nine requested records directly by rsID with proxies disabled. Recalculation gave P = 0.4023 for LDL (ieu-b-110), 0.0897 for HDL (ieu-b-109) and 0.2363 for triglycerides (ieu-b-111). A separate European GLGC analysis (with UK Biobank overlap) gave P = 0.484 for LDL, 0.213 for HDL and 0.034 for triglycerides. All three exceed 0.05/3. [Audited estimates](output/mr_source_audit.csv) and [allele comparisons](output/mr_source_alleles.csv)

**Clinical comparisons.** The model reached the single-dose CRP nadir at 14.4 days (observed median 14) but started at 2.30 mg/L (observed mean 12.39). The predicted neutrophil nadir was 0.0016 × 10⁹/L (observed 1.64), and the predicted treated week-12 LDL change was −0.79% (observed +10.6%). For the ZEUS 15 mg monthly regimen the two-year treated-minus-untreated MACE difference was −1.90 percentage points. Digitized trial curves gave approximately +0.6 points, and the full-follow-up HR was 0.99 (95% CI 0.88–1.11). The event model used the project’s nominal 70 kg subject without a CKD-specific refit. Increasing CRP initial value and synthesis together by 9.65-fold changed absolute concentrations while preserving the early percentage plateau. [Clinical comparisons](output/external_benchmarks.csv), [baseline diagnostics](output/crp_baseline_diagnostics.csv), [single-dose study](https://pmc.ncbi.nlm.nih.gov/articles/PMC7754484/), [MEASURE](https://pmc.ncbi.nlm.nih.gov/articles/PMC4392313/) and [ZEUS](https://doi.org/10.1056/NEJMoa2612126)

**Reproduction from the fitted model.** Run the following from the repository root. Source extracts are included in `data/processed/`. The two Python retrieval scripts in `mr_analysis/` can refresh the EBI and GLGC inputs from their public releases. To download fresh primary lipid rows, set `OPENGWAS_JWT` for the R session and run `Rscript mr_analysis/audit_study_sources.R --refresh-lipids`. The offline audit uses the three bundled `ieu-b-*_audit_instruments.tsv` extracts.

```text
Rscript integration/chronic_morris.R
Rscript validation/external_benchmarks.R
Rscript mr_analysis/audit_study_sources.R
Rscript validation/report_audit.R
Rscript -e "testthat::test_dir('tests', reporter='summary')"
```

The project suite passed all 227 checks (zero failures, errors or skips), including the calendar-month dosing check. The reporting check also verified the 48 sensitivity rankings and 14 clinical comparisons.

## Publication and further model development

The planned computational work is complete. The independent clinical checks show that the current event, neutrophil and lipid modules need additional data and model development before quantitative clinical use. Author names, affiliations, correspondence and authorization for public deposit remain with the authors.
