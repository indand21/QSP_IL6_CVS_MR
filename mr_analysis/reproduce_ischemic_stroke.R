# Run from the project root with Rscript mr_analysis/reproduce_ischemic_stroke.R.
# Source subset: original columns and allele order from MEGASTROKE.2.AIS.EUR.out
# https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST006001-GCST007000/GCST006908/
library(data.table)
library(ggplot2)
source("mr_analysis/mr_config.R")
source("mr_analysis/02_harmonization.R")
source("mr_analysis/03_mr_analysis.R")

set.seed(20261208)
name <- "Stroke_ischemic"
exposure <- fread("output/il6r_instruments.csv")
raw <- fread("data/processed/GCST006908_IL6R_instruments.tsv")
stopifnot(!anyDuplicated(raw$MarkerName), setequal(raw$MarkerName, exposure$SNP))
outcome <- raw[, .(SNP = MarkerName, effect_allele = toupper(Allele1),
                   other_allele = toupper(Allele2), beta = Effect, se = StdErr,
                   eaf = Freq1, pval = `P-value`, N = 440328L,
                   id.outcome = "ebi-a-GCST006908")]
h <- harmonize_single_outcome(exposure, name, outcome)
a <- h$harmonised_object
stopifnot(nrow(a) == nrow(raw), all(a$mr_keep), all(a$id.outcome == "ebi-a-GCST006908"))
fit <- run_mr_analysis(h, outcome_name = name)
ivw <- fit$results[fit$results$method == "Inverse variance weighted", ]
# Independently verify the IVW coefficient and the allele orientation from the original rows.
idx <- match(a$SNP, raw$MarkerName)
aligned <- ifelse(a$effect_allele.exposure == toupper(raw$Allele1[idx]), 1, -1) * raw$Effect[idx]
stopifnot(isTRUE(all.equal(aligned, a$beta.outcome)), nrow(fit$results) == 5)
ref <- lm(aligned ~ 0 + a$beta.exposure, weights = 1 / a$se.outcome^2)
ref_se <- sqrt(vcov(ref)[1, 1]) / min(1, summary(ref)$sigma)
stopifnot(abs(coef(ref)[1] - ivw$b) < 1e-10, abs(ref_se - ivw$se) < 1e-10)

results <- lapply(setNames(names(mr_config$outcome_ids), names(mr_config$outcome_ids)),
                  function(nm) if (nm == name) fit else readRDS(paste0("output/mr_results_", nm, ".rds")))
combined <- export_mr_results(results, save = FALSE)
stopifnot(nrow(combined) == 40, length(unique(combined$outcome_name)) == 8)
saveRDS(h, "data/processed/harmonized_Stroke_ischemic.rds")
saveRDS(fit, "output/mr_results_Stroke_ischemic.rds")
for (file in c("output/mr_results.csv", "output/mr_results_all.csv")) fwrite(combined, file)
counts <- fread("data/processed/harmonization_summary.csv")
fwrite(rbindlist(list(counts[outcome_name != name], as.data.table(h$stats)), fill = TRUE),
       "data/processed/harmonization_summary.csv")

loo <- as.data.table(TwoSampleMR::mr_leaveoneout(a))
loo[, `:=`(ci_lower = b - 1.96 * se, ci_upper = b + 1.96 * se, outcome_name = name)]
het <- as.data.table(fit$heterogeneity)
pleio <- as.data.table(fit$pleiotropy)
q <- het[method == "Inverse variance weighted"]
summary <- data.table(test = c("IVW Cochran Q", "MR-Egger intercept"),
                      statistic = c(q$Q, pleio$egger_intercept),
                      pval = c(q$Q_pval, pleio$pval), outcome_name = name)
sensitivity <- list(outcome_name = name, leave_one_out = list(results = loo, full_result = ivw, outcome_name = name),
                    heterogeneity = het, pleiotropy = pleio, summary = summary)
saveRDS(sensitivity, "output/sensitivity_results_Stroke_ischemic.rds")
fwrite(summary, "output/sensitivity_summary_Stroke_ischemic.csv")
p <- ggplot(loo, aes(y = SNP, x = exp(b), xmin = exp(ci_lower), xmax = exp(ci_upper))) +
  geom_vline(xintercept = 1, colour = "grey65", linetype = 2) +
  geom_errorbar(orientation = "y", width = 0.14) + geom_point() +
  labs(x = "Ischemic stroke odds ratio (95% CI)", y = "Instrument omitted") + theme_classic()
ggsave("figures/leave_one_out_Stroke_ischemic.png", p, width = 6, height = 3.4, dpi = 180)
# Rebuild displays from the same eight result objects used for the combined table.
labels <- c(CAD = "Coronary artery disease", HF = "Heart failure", Stroke = "Any stroke",
            Stroke_ischemic = "Ischemic stroke", LDL = "LDL cholesterol", HDL = "HDL cholesterol",
            Triglycerides = "Triglycerides", Infection = "Infection")
ivw_all <- combined[method == "Inverse variance weighted"]
ivw_all[, trait := factor(labels[outcome_name], levels = rev(labels))]
forest <- ggplot(ivw_all, aes(x = b, y = trait, xmin = ci_lower, xmax = ci_upper)) +
  geom_vline(xintercept = 0, linetype = 2, colour = "grey60") +
  geom_errorbar(orientation = "y", width = 0.14) + geom_point(colour = "#245879", size = 2.8) +
  labs(x = "IVW estimate on the outcome GWAS scale (95% CI)", y = NULL) + theme_classic(base_size = 12)
ggsave("figures/mr_forest.png", forest, width = 7, height = 4.4, dpi = 200)

all_h <- lapply(names(results), function(nm) {
  d <- as.data.table(readRDS(paste0("data/processed/harmonized_",nm,".rds"))$harmonized)
  d[, .(SNP, beta.exposure, beta.outcome, se.outcome, outcome_name = nm)]
})
variants <- rbindlist(all_h)
variants[, trait := labels[outcome_name]]
hplot <- ggplot(variants, aes(beta.exposure, beta.outcome, colour = SNP)) + geom_point(size = 2) +
  facet_wrap(~ trait, scales = "free_y", ncol = 4) +
  labs(x = "IL6R pQTL effect", y = "Aligned outcome GWAS effect") +
  theme_bw(base_size = 10) + theme(legend.position = "bottom")
ggsave("figures/instrument_outcome_effects.png", hplot, width = 9, height = 5, dpi = 200)
variants[, ratio := beta.outcome / beta.exposure]
variant_plot <- ggplot(variants, aes(x = SNP, y = ratio)) +
  geom_hline(yintercept = 0, colour = "grey70") + geom_point() +
  facet_wrap(~ trait, scales = "free_y", ncol = 2) + coord_flip() +
  labs(x = NULL, y = "Single-instrument Wald ratio (outcome GWAS scale)") + theme_bw(base_size = 10)
ggsave("figures/single_instrument_wald_ratios.png", variant_plot, width = 8, height = 7, dpi = 200)
q_all <- rbindlist(lapply(names(results), function(nm) {
  x <- as.data.table(results[[nm]]$heterogeneity)[method == "Inverse variance weighted"]
  data.table(trait = labels[[nm]], p = x$Q_pval)
}))
qplot <- ggplot(q_all, aes(-log10(p), reorder(trait, p))) + geom_point() +
  geom_vline(xintercept = -log10(0.05), linetype = 2) + theme_classic() +
  labs(x = "IVW heterogeneity, -log10(P)", y = NULL)
ggsave("figures/ivw_heterogeneity.png", qplot, width = 6, height = 4, dpi = 200)
print(ivw)
