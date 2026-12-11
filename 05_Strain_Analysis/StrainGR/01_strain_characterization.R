#title:  01_strain_characterization.R | what each StrainGR strain call looks like
#input:  Tables/00_samples.csv, Tables/00_strains.csv
#output: Tables/01_*.csv
#
# Questions
#   - How much of each reference genome is callable, and how does that depend on coverage?
#   - How divergent are the strains from their closest reference (snpPct)?
#   - How common are multi-allelic positions (possible mixtures of closely related strains),
#     low-mapping-quality regions and gaps?
#   - How many strains does a sample carry, and does that depend on E. coli coverage?
#
# StrainGR definitions (StrainGE docs, checked against the numbers in script 00)
#   callablePct  = callable / genome length: positions with strong evidence for an allele
#   confirmedPct = confirmed / callable: callable positions that carry the reference allele
#   snpPct       = snps / (callable - multi): single-allele positions that differ from the
#                  reference = divergence from the closest reference (100 - snpPct ~ ANI)
#   multiPct     = multi / callable: positions with strong evidence for >1 allele
#   lowmqPct, highPct = low-mapping-quality / abnormally-high-coverage positions / length
#   gapCount, gapLength = predicted regions absent from the sample strain
#
# Sections
#   1. Setup
#   2. Metrics by coverage class
#   3. Coverage dependence of each metric
#   4. Well-covered strains: dominant vs minor, time point x arm
#   5. Possible mixtures (high multi-allelic rate for the coverage)
#   6. Within-sample strain diversity
#   7. Reference genome prevalence
#   8. Save


# ── 1 │ Setup ──────────────────────────────────────────────────────────────────
source("R/_setup.R")
samples <- read_table("00_samples")
strains <- read_table("00_strains")
strains[, `:=`(cov_class    = cov_class(coverage),
               role         = fifelse(dominant, "Dominant", "Minor"),
               well_covered = coverage >= COV_SNP_PRIMARY)]

METRICS <- c("coverage", "callablePct", "confirmedPct", "snpPct", "multiPct",
             "lowmqPct", "highPct", "gapCount", "gapLength")
strains[, (METRICS) := lapply(.SD, as.numeric), .SDcols = METRICS]   # one numeric type for melt()
long <- melt(strains, id.vars = c("sample_id", "ref", "TP", "arm", "role", "cov_class", "well_covered"),
             measure.vars = METRICS, variable.name = "metric")
describe <- function(v) list(n = length(v), median = median(v),
                             q25 = quantile(v, 0.25, names = FALSE), q75 = quantile(v, 0.75, names = FALSE))


# ── 2 │ Metrics by coverage class ──────────────────────────────────────────────
by_coverage <- long[, describe(value), keyby = .(metric, cov_class)]


# ── 3 │ Coverage dependence of each metric ─────────────────────────────────────
# Descriptive Spearman correlation (calls from one participant are not independent: no p-values)
coverage_dependence <- melt(strains[, lapply(.SD, function(v) round(cor(v, coverage, method = "spearman"), 3)),
                                    .SDcols = setdiff(METRICS, "coverage")],
                            measure.vars = setdiff(METRICS, "coverage"),
                            variable.name = "metric", value.name = "spearman_rho_with_coverage")


# ── 4 │ Well-covered strains ───────────────────────────────────────────────────
# SNP-based metrics are only compared where coverage is high enough (see _setup.R)
well       <- long[well_covered == TRUE]
by_role    <- well[, describe(value), keyby = .(metric, role)]
by_tp_arm  <- well[, describe(value), keyby = .(metric, TP, arm)]
n_assessable <- strains[, .(calls = .N, well_covered = sum(coverage >= COV_SNP_PRIMARY),
                            pct_well_covered = round(100 * mean(coverage >= COV_SNP_PRIMARY), 1)),
                        keyby = .(TP, arm)]


# ── 5 │ Possible mixtures ──────────────────────────────────────────────────────
# multiPct rises with coverage, so it is judged within its coverage class: calls above the
# 95th percentile of their class may carry >1 closely related strain on one reference.
strains[, multi_flag := multiPct > quantile(multiPct, 0.95), by = cov_class]
mixture_summary <- strains[, .(calls = .N, flagged = sum(multi_flag),
                               pct_flagged = round(100 * mean(multi_flag), 1)), keyby = .(TP, arm)]


# ── 6 │ Within-sample strain diversity ─────────────────────────────────────────
diversity <- strains[, .(n_strains = .N,
                         strain_shannon = -sum(share * log(share)),
                         effective_strains = exp(-sum(share * log(share))),   # Hill number q = 1
                         dominant_share = max(share)), by = sample_id]
diversity <- merge(samples[, .(sample_id, participant, TP, arm, status, ecoli_cov, depth)],
                   diversity, by = "sample_id", all.x = TRUE)
diversity[status == "No E. coli strain", n_strains := 0L]

diversity_by_tp_arm <- diversity[status == "Strain(s) detected",
                                 .(samples_with_strain = .N,
                                   pct_multi_strain = round(100 * mean(n_strains >= 2), 1),
                                   mean_strains = round(mean(n_strains), 2),
                                   median_effective_strains = round(median(effective_strains), 2),
                                   median_dominant_share = round(median(dominant_share), 3)),
                                 keyby = .(TP, arm)]

# Richness depends on how much E. coli was sequenced -> models in script 04 adjust for it
richness_by_coverage <- diversity[status == "Strain(s) detected",
                                  .(samples = .N, mean_strains = round(mean(n_strains), 2),
                                    pct_multi_strain = round(100 * mean(n_strains >= 2), 1)),
                                  keyby = .(ecoli_cov_class = cov_class(ecoli_cov))]


# ── 7 │ Reference genome prevalence ────────────────────────────────────────────
reference_prevalence <- strains[, .(calls = .N,
                                    participants = uniqueN(participant),
                                    participants_placebo = uniqueN(participant[arm == "Placebo"]),
                                    participants_azithro = uniqueN(participant[arm == "Azithromycin"]),
                                    calls_D1 = sum(TP == "D1"), calls_D4 = sum(TP == "D4"), calls_D180 = sum(TP == "D180"),
                                    times_dominant = sum(dominant),
                                    median_share = round(median(share), 3),
                                    median_snpPct_well_covered = median(snpPct[coverage >= COV_SNP_PRIMARY])),
                                by = .(ref, strain_name, isolation_source, host, country)][order(-participants, -calls)]


# ── 8 │ Save ───────────────────────────────────────────────────────────────────
save_table(by_coverage,          "01_metrics_by_coverage_class")
save_table(coverage_dependence,  "01_metric_coverage_dependence")
save_table(by_role,              "01_metrics_dominant_vs_minor_well_covered")
save_table(by_tp_arm,            "01_metrics_by_timepoint_arm_well_covered")
save_table(n_assessable,         "01_well_covered_calls_by_timepoint_arm")
save_table(mixture_summary,      "01_possible_mixtures_by_timepoint_arm")
save_table(diversity,            "01_sample_strain_diversity")
save_table(diversity_by_tp_arm,  "01_diversity_by_timepoint_arm")
save_table(richness_by_coverage, "01_richness_by_ecoli_coverage")
save_table(reference_prevalence, "01_reference_prevalence")
save_table(strains[, .(sample_id, participant, TP, arm, ref, coverage, cov_class, share, role, multi_flag)],
           "01_strain_characterization")

print(coverage_dependence); print(diversity_by_tp_arm); print(richness_by_coverage); print(mixture_summary)
