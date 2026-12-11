#title:  02_pairwise_genomic_similarity.R | how similar are samples of the same participant?
#input:  Tables/00_samples.csv, Tables/00_strains.csv
#output: Tables/02_*.csv
#
# IMPORTANT - what these data can and cannot show
#   Alignment-based similarity between two samples (common callable genome, ACNI,
#   gap Jaccard similarity) comes from 'straingr compare', which needs the per-sample
#   HDF5 files. No compare output or HDF5 file is available here (script 00), so the
#   published match rule (common callable > 0.5%, gap Jaccard > 0.95, ACNI > 99.95%;
#   Worby et al. 2022) CANNOT be applied. Two lower-resolution measures are used instead:
#     A. Reference sharing: do two samples carry the same reference genomes?
#        (Jaccard on reference sets, Bray-Curtis similarity on strain shares)
#     B. SNP-summary concordance: for the same reference, do the two strains differ from
#        it by a similar amount (|difference in snpPct|)? Same strain -> similar snpPct;
#        similar snpPct does not prove the same strain.
#   Both are compared with BETWEEN-participant pairs, the chance expectation.
#
# Sections
#   1. Setup
#   2. Within-host sample pairs
#   3. A. Reference sharing: within-host vs between-host
#   4. B. SNP-summary concordance of same-reference pairs
#   5. Pairs to confirm with 'straingr compare'
#   6. Save


# ── 1 │ Setup ──────────────────────────────────────────────────────────────────
source("R/_setup.R")
samples <- read_table("00_samples")
strains <- read_table("00_strains")
N_PERM  <- 999

# named share vector per sample: c(ref = share, ...)
share_vec <- strains[, .(v = list(setNames(share, ref))), by = sample_id]
share_vec <- setNames(share_vec$v, share_vec$sample_id)

# Similarity of two samples from their strain shares
similarity <- function(a, b) {
  refs <- union(names(a), names(b))
  x <- a[refs]; y <- b[refs]; x[is.na(x)] <- 0; y[is.na(y)] <- 0
  c(shared = length(intersect(names(a), names(b))),
    jaccard = length(intersect(names(a), names(b))) / length(refs),
    bray_curtis_sim = sum(pmin(x, y)))                         # shares sum to 1 in each sample
}


# ── 2 │ Within-host sample pairs ───────────────────────────────────────────────
usable <- samples[status %in% c("Strain(s) detected", "No E. coli strain")]   # StrainGR result known
pairs <- rbindlist(lapply(seq_len(nrow(INTERVALS)), function(i) {
  iv <- INTERVALS[i]
  merge(usable[TP == iv$t1, .(participant, arm, sample_1 = sample_id, n_1 = n_strains, ecoli_cov_1 = ecoli_cov,
                              dominant_1 = dominant_ref)],
        usable[TP == iv$t2, .(participant, sample_2 = sample_id, n_2 = n_strains, ecoli_cov_2 = ecoli_cov,
                              dominant_2 = dominant_ref)],
        by = "participant")[, interval := iv$interval]
}))
pairs[, `:=`(min_ecoli_cov = pmin(ecoli_cov_1, ecoli_cov_2), same_dominant = dominant_1 == dominant_2)]
pairs[, pair_type := fcase(n_1 > 0 & n_2 > 0, "Strains at both",
                           n_1 > 0,           "Strains at first only",
                           n_2 > 0,           "Strains at second only",
                           default = "No strain at either")]
both <- pairs[pair_type == "Strains at both"]
both[, c("shared", "jaccard", "bray_curtis_sim") :=
       transpose(Map(function(a, b) similarity(share_vec[[a]], share_vec[[b]]), sample_1, sample_2))]
pairs <- merge(pairs, both[, .(participant, interval, shared, jaccard, bray_curtis_sim)],
               by = c("participant", "interval"), all.x = TRUE)
pairs[pair_type != "Strains at both", same_dominant := NA]


# ── 3 │ A. Reference sharing: within-host vs between-host ──────────────────────
# Null: pair each participant's first sample with ANOTHER participant's second sample
# (same arm, same interval). Permuting the second samples keeps every sample's own strain
# set, so a higher within-host similarity means persistence beyond population-level sharing.
mean_jaccard <- function(s1, s2) mean(mapply(function(a, b) similarity(share_vec[[a]], share_vec[[b]])[["jaccard"]], s1, s2))

reference_sharing <- both[, {
  obs  <- mean(jaccard)
  null <- replicate(N_PERM, mean_jaccard(sample_1, sample(sample_2)))
  .(pairs = .N, within_host_mean_jaccard = round(obs, 3),
    pct_sharing_any_reference = round(100 * mean(shared > 0), 1),
    between_host_mean_jaccard = round(mean(null), 4),
    perm_p = (1 + sum(null >= obs)) / (1 + N_PERM))
}, keyby = .(interval, arm)]

# Does reference sharing depend on how much E. coli was sequenced? If the same strain is
# given different references at low coverage, sharing rises with coverage.
# One pair per participant per interval -> ordinary logistic regression is valid.
both[, cov_pair_class := cut(min_ecoli_cov, c(0, 0.5, 2, Inf), c("<0.5x", "0.5-2x", ">=2x"), right = FALSE)]
sharing_by_coverage <- both[, .(pairs = .N, pct_sharing_any_reference = round(100 * mean(shared > 0), 1),
                                pct_same_dominant = round(100 * mean(same_dominant), 1),
                                mean_jaccard = round(mean(jaccard), 3)),
                            keyby = .(interval, cov_pair_class)]
sharing_trend <- both[, {
  fit <- summary(glm(shared > 0 ~ log10(min_ecoli_cov), family = binomial))$coefficients
  .(pairs = .N, OR_per_10fold_coverage = round(exp(fit[2, 1]), 2),
    ci_low = round(exp(fit[2, 1] - 1.96 * fit[2, 2]), 2), ci_high = round(exp(fit[2, 1] + 1.96 * fit[2, 2]), 2),
    p = signif(fit[2, 4], 3))
}, keyby = interval]


# ── 4 │ B. SNP-summary concordance of same-reference pairs ─────────────────────
cols <- c("sample_id", "participant", "TP", "arm", "ref", "coverage", "callablePct", "snpPct", "multiPct", "share")
st   <- strains[, ..cols]

# within-host: the same reference at both time points of an interval
same_ref_within <- rbindlist(lapply(seq_len(nrow(INTERVALS)), function(i) {
  iv <- INTERVALS[i]
  merge(st[TP == iv$t1], st[TP == iv$t2], by = c("participant", "arm", "ref"),
        suffixes = c("_1", "_2"))[, interval := iv$interval]
}))
# between-host: the same reference in two different participants (any time point)
same_ref_between <- merge(st, st, by = "ref", allow.cartesian = TRUE,
                          suffixes = c("_1", "_2"))[participant_1 < participant_2]
same_ref_within[,  `:=`(delta_snpPct = abs(snpPct_1 - snpPct_2), min_cov = pmin(coverage_1, coverage_2))]
same_ref_between[, `:=`(delta_snpPct = abs(snpPct_1 - snpPct_2), min_cov = pmin(coverage_1, coverage_2))]

# Percentile of each within-host |delta| among between-host pairs of the SAME reference
# (both members above the coverage threshold). Under 'no persistence' it is ~Uniform(0,1).
concordance <- function(threshold, min_between = 5) {
  w <- same_ref_within[min_cov >= threshold]
  b <- same_ref_between[min_cov >= threshold, .(between = list(delta_snpPct)), by = ref]
  w <- merge(w, b, by = "ref", all.x = TRUE)
  w[, n_between := lengths(between)]
  w[, percentile := fifelse(n_between >= min_between,
                            mapply(function(d, bt) (sum(bt < d) + 0.5 * sum(bt == d)) / length(bt), delta_snpPct, between),
                            NA_real_)]
  w[, `:=`(between = NULL, coverage_threshold = threshold)][]
}
conc_all <- rbindlist(lapply(COV_SNP_SENS, concordance))

# One pair per participant x reference (earliest interval) so the pairs are independent.
# Test: is the within-host |delta| below the median of its reference's between-host pairs
# more often than the 50% expected by chance? (one-sided binomial test)
first_pair <- conc_all[!is.na(percentile)][order(coverage_threshold, participant, ref, match(interval, INTERVALS$interval))][
  , .SD[1], by = .(coverage_threshold, participant, ref)]
snp_concordance <- first_pair[, .(pairs = .N,
                                  median_delta_within = median(delta_snpPct),
                                  pct_below_between_median = round(100 * mean(percentile < 0.5), 1),
                                  pct_more_similar_than_95pct_between = round(100 * mean(percentile <= 0.05), 1),
                                  binomial_p = binom.test(sum(percentile < 0.5), .N, 0.5, alternative = "greater")$p.value),
                              keyby = coverage_threshold]
snp_concordance[, median_delta_between := sapply(coverage_threshold, function(th)
  median(same_ref_between[min_cov >= th, delta_snpPct]))]


# ── 5 │ Pairs to confirm with 'straingr compare' ───────────────────────────────
# Every within-host same-reference pair, classified at the primary coverage threshold.
confirm <- merge(same_ref_within[, .(participant, arm, interval, ref, sample_id_1, sample_id_2,
                                     coverage_1, coverage_2, snpPct_1, snpPct_2, delta_snpPct)],
                 conc_all[coverage_threshold == COV_SNP_PRIMARY, .(participant, interval, ref, percentile)],
                 by = c("participant", "interval", "ref"), all.x = TRUE)
confirm[, snp_summary_class := fcase(is.na(percentile), "Not assessable (coverage or too few between-host pairs)",
                                     percentile <= 0.05, "Concordant (more similar than 95% of between-host pairs)",
                                     default = "Not distinguishable from between-host pairs")]
confirm[, `:=`(hdf5_1 = paste0(straingr_id(sample_id_1), ".hdf5"),   # StrainGE file names (13708 short IDs)
               hdf5_2 = paste0(straingr_id(sample_id_2), ".hdf5"))]


# ── 6 │ Save ───────────────────────────────────────────────────────────────────
save_table(pairs,              "02_within_host_pairs")
save_table(reference_sharing,  "02_reference_sharing_within_vs_between")
save_table(sharing_by_coverage, "02_reference_sharing_by_coverage")
save_table(sharing_trend,      "02_reference_sharing_coverage_trend")
save_table(conc_all,           "02_snp_concordance_pairs_all_thresholds")
save_table(snp_concordance,    "02_snp_concordance_test")
save_table(same_ref_between[min_cov >= min(COV_SNP_SENS), .(ref, participant_1, participant_2, TP_1, TP_2,
                                                           min_cov, delta_snpPct)], "02_between_host_same_reference_pairs")
save_table(confirm[order(participant, ref, interval)], "02_pairs_for_straingr_compare")

print(reference_sharing); print(sharing_by_coverage); print(sharing_trend)
print(snp_concordance); print(confirm[, .N, by = snp_summary_class])
