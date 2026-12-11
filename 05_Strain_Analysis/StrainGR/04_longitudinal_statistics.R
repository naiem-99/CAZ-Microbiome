#title:  04_longitudinal_statistics.R | treatment-associated change, repeated measures
#input:  Tables/00_samples.csv, Tables/01_sample_strain_diversity.csv,
#        Tables/02_within_host_pairs.csv, Tables/03_strain_transitions.csv,
#        Tables/03_dominant_strain_fate.csv
#output: Tables/04_*.csv, Plots/Diagnostics/*.png
#
# Design: 261 participants (one stool series per household), D1 / D4 / D180, randomised to
# Placebo or single-dose Azithromycin. Repeated samples of a participant are NOT
# independent: sample-level outcomes get a random intercept per participant. Time has
# three fixed visits, so it is a factor (a spline would need more time points).
# D1 is treated as baseline (enrolment); confirm with the protocol that D1 stool was
# collected before the dose.
#
# Outcomes (P = primary contrast, BH-adjusted as one family; S = secondary)
#   M1 E. coli strain detected (StrainGST), all samples        GLMM binomial
#   M2 E. coli relative abundance (Kraken, log10 %)             LMM
#   M3 strain richness when E. coli detected (1, 2, 3, 4+)       ordinal mixed model (CLMM);
#      a zero-truncated Poisson GLMM is the sensitivity model (it fitted poorly: under-dispersed)
#      P: difference between arms in the change from D1 to D4 and from D1 to D180
#   M4 reference retained D1 -> D4 (strain level, informative)  GLMM binomial      P: arm
#   M5 >= 1 baseline reference detected again at D180          Fisher exact       S
#   M6 any reference shared between two time points             logistic (1 pair per participant)
#      P: arm, D1-D4 and D1-D180;  S: D4-D180
#
# Sections
#   1. Setup and model data
#   2. Helpers (contrasts, diagnostics)
#   3. Power: minimal detectable differences
#   4. Sample-level models M1-M3
#   5. Transition-level models M4-M6
#   6. Sensitivity analyses
#   7. Multiple testing (Benjamini-Hochberg) and save


# ── 1 │ Setup and model data ──────────────────────────────────────────────────
source("R/_setup.R")
suppressPackageStartupMessages({ library(lme4); library(lmerTest); library(glmmTMB); library(emmeans) })
emm_options(lmer.df = "satterthwaite")

samples     <- read_table("00_samples")
diversity   <- read_table("01_sample_strain_diversity")
pairs       <- read_table("02_within_host_pairs")
transitions <- read_table("03_strain_transitions")
dom_fate    <- read_table("03_dominant_strain_fate")

samples[, `:=`(detected   = as.integer(gst_detected == 1),
               log_depth  = as.numeric(scale(log10(depth), scale = FALSE)),     # centred
               log_ecoli  = log10(ecoli_pct + min(ecoli_pct[ecoli_pct > 0]) / 2))]
rich <- merge(diversity[status == "Strain(s) detected", .(sample_id, n_strains)],
              samples[, .(sample_id, participant, TP, arm, seq_run, ecoli_cov)], by = "sample_id")
rich[, `:=`(log_cov  = as.numeric(scale(log10(ecoli_cov), scale = FALSE)),
            richness = factor(pmin(n_strains, 4), 1:4, c("1", "2", "3", "4+"), ordered = TRUE))]

ret <- transitions[interval == "D1-D4" & outcome %in% c("Retained", "Not detected, adequate depth")]
ret[, `:=`(retained = as.integer(outcome == "Retained"), log2_share = log2(share_t1),
           log_min_cov = log10(min_ecoli_cov))]


# ── 2 │ Helpers ───────────────────────────────────────────────────────────────
ci_cols <- function(s) {                      # emmeans summaries name CI columns differently
  s <- as.data.table(s)
  setnames(s, grep("LCL$|lower\\.CL$", names(s), value = TRUE), "lo")
  setnames(s, grep("UCL$|upper\\.CL$", names(s), value = TRUE), "hi")
  s
}
# Arm contrasts from a model with arm x TP: Azithromycin vs Placebo at each TP, and the
# difference between arms in the change from D1 (interaction contrast). back = exp or 10^x.
tp_contrasts <- function(fit, outcome, scale_name, back = exp) {
  emm <- emmeans(fit, ~ TP * arm)
  at_tp <- ci_cols(summary(contrast(emmeans(fit, ~ arm | TP), "revpairwise"), infer = TRUE))
  did   <- ci_cols(summary(contrast(emm, interaction = c("trt.vs.ctrl1", "revpairwise")), infer = TRUE))
  within <- ci_cols(summary(contrast(emmeans(fit, ~ TP | arm), "trt.vs.ctrl1"), infer = TRUE))
  rbind(at_tp[, .(contrast = paste("Azithromycin vs Placebo at", TP), type = "arm at time point", estimate, lo, hi, p.value)],
        did[,   .(contrast = paste("Difference in change", TP_trt.vs.ctrl1), type = "difference in change", estimate, lo, hi, p.value)],
        within[, .(contrast = paste(arm, contrast), type = "change within arm", estimate, lo, hi, p.value)])[
    , `:=`(outcome = outcome, scale = scale_name, estimate = back(estimate), lo = back(lo), hi = back(hi))][]
}
# Arm coefficient of a (G)LM(M) as an odds ratio
arm_or <- function(fit, outcome, contrast) {
  b <- summary(fit)$coefficients["armAzithromycin", ]
  data.table(outcome = outcome, contrast = contrast, type = "arm", scale = "odds ratio",
             estimate = exp(b[1]), lo = exp(b[1] - 1.96 * b[2]), hi = exp(b[1] + 1.96 * b[2]), p.value = b[4])
}
# Diagnostics: singular fit, random-effect SD, latent-scale ICC (binomial), calibration
diag_glmm <- function(fit, name) {
  sd_re <- attr(VarCorr(fit)$participant, "stddev")
  data.table(model = name, n_obs = nobs(fit), n_participants = ngrps(fit)[["participant"]],
             singular = isSingular(fit), converged = is.null(fit@optinfo$conv$lme4$messages),
             re_sd = sd_re, icc_latent = sd_re^2 / (sd_re^2 + pi^2 / 3))
}
# Simulation-based residual check (the DHARMa idea): randomised PIT residuals of the observed
# response among responses simulated from the fitted model are ~Uniform(0,1) if the model fits.
pit_check <- function(fit, name, nsim = 250) {
  sims <- as.matrix(simulate(fit, nsim = nsim))
  y    <- as.numeric(model.response(model.frame(fit)))
  pit  <- rowMeans(sims < y) + runif(length(y)) * rowMeans(sims == y)
  png(file.path(OUT$diag, paste0(name, "_PIT_residuals.png")), width = 1000, height = 800, res = 200)
  hist(pit, breaks = 20, main = paste(name, "simulated (PIT) residuals"), xlab = "PIT residual", col = "#84b9f3", border = "white")
  abline(h = length(pit) / 20, lty = 2); dev.off()
  ks <- suppressWarnings(ks.test(pit, "punif"))
  data.table(model = name, n = length(y), ks_D = round(ks$statistic, 3), ks_p = signif(ks$p.value, 3))
}


# ── 3 │ Power: minimal detectable differences (80% power, two-sided alpha 0.05) ─
mdd <- function(outcome, n1, n2, p0) {
  n <- 2 / (1 / n1 + 1 / n2)                                  # harmonic mean per arm
  p2 <- function(p) tryCatch(power.prop.test(n = n, p1 = p, power = 0.8)$p2, error = function(e) NA_real_)
  data.table(outcome, n_placebo = n1, n_azithro = n2, placebo_proportion = round(p0, 3),
             detectable_lower = round(1 - p2(1 - p0), 3), detectable_higher = round(p2(p0), 3))
}
at_d4     <- samples[TP == "D4"]
shared_d4 <- pairs[interval == "D1-D4" & pair_type == "Strains at both"]
dom_d4    <- dom_fate[interval == "D1-D4" & fate %in% c("Retained, dominant", "Retained, minor", "Not detected, adequate depth")]
power_table <- rbind(
  mdd("E. coli strain detected at D4", at_d4[arm == "Placebo", .N], at_d4[arm == "Azithromycin", .N],
      at_d4[arm == "Placebo", mean(detected)]),
  mdd("Any reference shared D1-D4", shared_d4[arm == "Placebo", .N], shared_d4[arm == "Azithromycin", .N],
      shared_d4[arm == "Placebo", mean(shared > 0)]),
  mdd("Dominant reference retained D1-D4 (informative)", dom_d4[arm == "Placebo", .N], dom_d4[arm == "Azithromycin", .N],
      dom_d4[arm == "Placebo", mean(startsWith(fate, "Retained"))]))


# ── 4 │ Sample-level models ────────────────────────────────────────────────────
ctrl <- glmerControl(optimizer = "bobyqa", optCtrl = list(maxfun = 2e5))

m1 <- glmer(detected ~ arm * TP + log_depth + (1 | participant), data = samples, family = binomial, control = ctrl)
m2 <- lmer(log_ecoli ~ arm * TP + (1 | participant), data = samples)
m3 <- ordinal::clmm(richness ~ arm * TP + log_cov + (1 | participant), data = rich)
m3_poisson <- glmmTMB(n_strains ~ arm * TP + log_cov + (1 | participant), data = rich, family = truncated_poisson)

results <- rbind(
  tp_contrasts(m1, "M1 E. coli strain detected", "odds ratio"),
  tp_contrasts(m2, "M2 E. coli relative abundance (Kraken)", "fold change ratio", back = function(x) 10^x),
  tp_contrasts(m3, "M3 strain richness (coverage-adjusted)", "cumulative odds ratio"))

re_sd_m3 <- sqrt(VarCorr(m3)[[1]][1])
diagnostics <- rbind(
  diag_glmm(m1, "M1"),
  data.table(model = "M2", n_obs = nobs(m2), n_participants = ngrps(m2)[["participant"]], singular = isSingular(m2),
             re_sd = attr(VarCorr(m2)$participant, "stddev"),
             icc_latent = { v <- as.data.frame(VarCorr(m2))$vcov; v[1] / sum(v) }),       # ICC (Gaussian)
  data.table(model = "M3 (ordinal)", n_obs = nrow(rich), n_participants = rich[, uniqueN(participant)],
             converged = m3$optRes$convergence == 0, re_sd = re_sd_m3, icc_latent = re_sd_m3^2 / (re_sd_m3^2 + pi^2 / 3)),
  data.table(model = "M3 (truncated Poisson, sensitivity)", n_obs = nobs(m3_poisson), n_participants = rich[, uniqueN(participant)],
             re_sd = sqrt(VarCorr(m3_poisson)$cond$participant[1]),
             dispersion = sum(residuals(m3_poisson, type = "pearson")^2) / df.residual(m3_poisson)), fill = TRUE)

png(file.path(OUT$diag, "M2_residuals.png"), width = 1600, height = 800, res = 200)
par(mfrow = c(1, 2)); plot(fitted(m2), resid(m2), xlab = "Fitted", ylab = "Residual", main = "M2 residuals vs fitted", cex = 0.5)
qqnorm(resid(m2), main = "M2 normal Q-Q", cex = 0.5); qqline(resid(m2)); dev.off()

# M3 assumption: proportional odds (each term shifts all richness thresholds equally).
# nominal_test() needs the fixed-effects model (clm), so this is an approximate check;
# a small p means that term's effect differs between the richness thresholds.
po_check <- as.data.table(ordinal::nominal_test(ordinal::clm(richness ~ arm * TP + log_cov, data = rich)),
                          keep.rownames = "term")


# ── 5 │ Transition-level models ────────────────────────────────────────────────
# M4: is a baseline reference still detected at D4? (informative transitions only)
m4 <- glmer(retained ~ arm + log2_share + log_min_cov + (1 | participant), data = ret, family = binomial, control = ctrl)
results <- rbind(results, arm_or(m4, "M4 reference retained D1-D4 (informative)", "Azithromycin vs Placebo"), fill = TRUE)
diagnostics <- rbind(diagnostics, diag_glmm(m4, "M4"), fill = TRUE)
share_effect <- data.table(term = c("log2 share at D1 (per doubling)", "log10 min E. coli coverage"),
                           OR = exp(fixef(m4)[c("log2_share", "log_min_cov")]),
                           p = summary(m4)$coefficients[c("log2_share", "log_min_cov"), 4])

# M5: any baseline reference detected again at D180 (participant level; few events -> exact test)
recur <- transitions[interval == "D1-D180" & outcome != "Missing sample",
                     .(any_retained = any(outcome == "Retained")), by = .(participant, arm)]
ft <- fisher.test(table(recur$arm, recur$any_retained))
results <- rbind(results, data.table(
  outcome = "M5 baseline reference detected at D180", contrast = "Azithromycin vs Placebo", type = "arm",
  scale = "odds ratio (Fisher)", estimate = ft$estimate, lo = ft$conf.int[1], hi = ft$conf.int[2], p.value = ft$p.value), fill = TRUE)

# M6: any reference shared between time points, adjusted for coverage (1 pair per participant)
for (iv in INTERVALS$interval) {
  d <- pairs[interval == iv & pair_type == "Strains at both"]
  m6 <- glm(shared > 0 ~ arm + log10(min_ecoli_cov), data = d, family = binomial)
  results <- rbind(results, arm_or(m6, "M6 any reference shared", paste("Azithromycin vs Placebo,", iv)), fill = TRUE)
}


# ── 6 │ Sensitivity analyses ───────────────────────────────────────────────────
sens <- rbind(
  # sequencing run (participant-level batch) as a fixed effect
  tp_contrasts(update(m1, . ~ . + factor(seq_run)), "M1 + sequencing run", "odds ratio"),
  tp_contrasts(update(m3, . ~ . + factor(seq_run)), "M3 + sequencing run", "cumulative odds ratio"),
  # richness without coverage adjustment (coverage may lie on the causal path)
  tp_contrasts(update(m3, . ~ . - log_cov), "M3 not coverage-adjusted", "cumulative odds ratio"),
  # count model for richness (under-dispersed, see the residual check)
  tp_contrasts(m3_poisson, "M3 zero-truncated Poisson GLMM", "rate ratio"),
  # single-contact households only: age group is reliable there
  tp_contrasts(update(m1, . ~ . + age_group, data = samples[demographics_reliable == TRUE]),
               "M1 single-contact households + age group", "odds ratio"))
# M4 bounds: every non-detection a loss / conservative detection limit 0.5x
ret_all  <- transitions[interval == "D1-D4" & outcome != "Missing sample"]
ret_all[, `:=`(retained = as.integer(outcome == "Retained"), log2_share = log2(share_t1), log_min_cov = log10(min_ecoli_cov))]
ret_dl05 <- ret_all[outcome_DL0.5 %in% c("Retained", "Not detected, adequate depth")]
sens <- rbind(sens,
  arm_or(update(m4, data = ret_all),  "M4 all non-detections = loss", "Azithromycin vs Placebo"),
  arm_or(update(m4, data = ret_dl05), "M4 detection limit 0.5x", "Azithromycin vs Placebo"),
  arm_or(update(m4, . ~ . - log_min_cov), "M4 not coverage-adjusted", "Azithromycin vs Placebo"), fill = TRUE)


# ── 7 │ Multiple testing and save ──────────────────────────────────────────────
results[, family := fifelse(
  (type == "difference in change") |
  (outcome %like% "^M4") | (outcome %like% "^M6" & !contrast %like% "D4-D180"), "primary", "secondary")]
results[, q_BH := p.adjust(p.value, "BH"), by = family]
results[, c("estimate", "lo", "hi") := lapply(.SD, signif, 3), .SDcols = c("estimate", "lo", "hi")]
results[, `:=`(p.value = signif(p.value, 3), q_BH = signif(q_BH, 3))]
sens[, c("estimate", "lo", "hi", "p.value") := lapply(.SD, signif, 3), .SDcols = c("estimate", "lo", "hi", "p.value")]

pit <- rbind(pit_check(m1, "M1"), pit_check(m3_poisson, "M3_truncated_Poisson"), pit_check(m4, "M4"))
save_table(power_table,  "04_power_minimal_detectable_difference")
save_table(results[order(family, outcome)], "04_treatment_contrasts")
save_table(sens,         "04_sensitivity_analyses")
save_table(diagnostics,  "04_model_diagnostics")
save_table(pit,          "04_simulated_residual_checks")
save_table(po_check,     "04_M3_proportional_odds_check")
save_table(share_effect, "04_retention_share_and_coverage_effects")
save_table(recur[, .N, keyby = .(arm, any_retained)], "04_M5_baseline_reference_at_D180")
writeLines(capture.output(sessionInfo()), file.path(OUT$reports, "sessionInfo.txt"))

print(power_table); print(results[family == "primary"]); print(diagnostics); print(pit); print(share_effect)
print(sens[outcome %like% "^M3" & type == "difference in change"])
