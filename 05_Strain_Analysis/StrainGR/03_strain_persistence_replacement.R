#title:  03_strain_persistence_replacement.R | reference-level persistence, loss and replacement
#input:  Tables/00_samples.csv, Tables/00_strains.csv, Tables/02_within_host_pairs.csv
#output: Tables/03_*.csv
#
# Unit of analysis: a "strain" = one StrainGST/StrainGR reference genome detected in a
# participant. The same reference at two time points is REFERENCE-LEVEL continuity: it is
# necessary but not sufficient for the same strain, and a changed reference is not proof
# of replacement (script 02: reference sharing depends strongly on coverage).
#
# Is a non-detection informative? For a reference detected elsewhere in the participant,
# expected coverage = its mean share in that participant x the sample's E. coli coverage.
# Expected coverage >= DL  -> "Not detected, adequate depth" (loss or marked decline)
# Expected coverage <  DL  -> "Not detected, low depth" (could be a detection failure)
#
# Sections
#   1. Setup
#   2. Participant x reference x time point grid
#   3. Trajectories across D1, D4, D180
#   4. Strain-level transitions between time points (with detection-limit sensitivity)
#   5. Fate of the dominant strain (persistence, dominance shift, candidate replacement)
#   6. Turnover, persistence span and coexistence
#   7. Save


# ── 1 │ Setup ──────────────────────────────────────────────────────────────────
source("R/_setup.R")
samples <- read_table("00_samples")
strains <- read_table("00_strains")
pairs   <- read_table("02_within_host_pairs")


# ── 2 │ Participant x reference x time point grid ─────────────────────────────
grid <- unique(strains[, .(participant, ref)])[, .(TP = factor(TP_LEVELS, TP_LEVELS)), by = .(participant, ref)]
grid <- merge(grid, samples[, .(participant, TP, sample_id, status, ecoli_cov)], by = c("participant", "TP"), all.x = TRUE)
grid <- merge(grid, unique(samples[, .(participant, arm)]), by = "participant")
grid <- merge(grid, strains[, .(participant, TP, ref, share, coverage, dominant)],
              by = c("participant", "TP", "ref"), all.x = TRUE)
grid[, mean_share := mean(share, na.rm = TRUE), by = .(participant, ref)]
grid[, `:=`(expected_cov = mean_share * ecoli_cov, detected = !is.na(share))]
grid[, state := fcase(is.na(status) | status == "StrainGR incomplete", "Missing sample",
                      detected & dominant,          "Detected, dominant",
                      detected,                     "Detected, minor",
                      expected_cov >= DL_PRIMARY,   "Not detected, adequate depth",
                      default =                     "Not detected, low depth")]


# ── 3 │ Trajectories across D1, D4, D180 ───────────────────────────────────────
# + detected   - not detected (adequate depth)   ~ not detected (low depth)   . missing
symbol <- function(state) fcase(startsWith(state, "Detected"), "+",
                                state == "Not detected, adequate depth", "-",
                                state == "Not detected, low depth", "~", default = ".")
traj <- grid[order(participant, ref, TP), .(arm = arm[1], pattern = paste(symbol(state), collapse = ""),
                                            n_detected = sum(detected), mean_share = mean_share[1],
                                            first_day = min(TP_DAY[as.character(TP[detected])]),
                                            last_day  = max(TP_DAY[as.character(TP[detected])])),
             by = .(participant, ref)]
at <- function(p, i) substr(p, i, i)
traj[, trajectory := fcase(
  grepl("\\.", pattern),                                  "Incomplete series",
  pattern == "+++",                                       "Detected at D1, D4 and D180",
  pattern == "+-+",                                       "Gap at D4 (adequate depth): lost then re-detected",
  pattern == "+~+",                                       "Gap at D4 (low depth): possible detection failure",
  at(pattern, 1) == "+" & at(pattern, 3) != "+",         "Baseline reference not detected at D180",
  at(pattern, 1) != "+" & at(pattern, 3) == "+",         "Detected at D180, not at D1",
  default =                                               "Detected at D4 only")]
traj[, span_days := last_day - first_day]
trajectory_summary <- traj[, .N, keyby = .(arm, trajectory)][, pct := round(100 * N / sum(N), 1), by = arm]
pattern_summary    <- traj[, .N, keyby = .(arm, pattern)]


# ── 4 │ Strain-level transitions ───────────────────────────────────────────────
# Every reference detected at t1, followed to t2 (D1->D4, D4->D180, D1->D180)
transitions <- rbindlist(lapply(seq_len(nrow(INTERVALS)), function(i) {
  iv <- INTERVALS[i]
  merge(grid[TP == iv$t1 & detected, .(participant, arm, ref, share_t1 = share, dominant_t1 = dominant,
                                       ecoli_cov_t1 = ecoli_cov)],
        grid[TP == iv$t2, .(participant, ref, state_t2 = state, expected_cov_t2 = expected_cov, ecoli_cov_t2 = ecoli_cov)],
        by = c("participant", "ref"))[, interval := iv$interval]
}))
transitions[, `:=`(share_class = share_class(share_t1),
                   min_ecoli_cov = pmin(ecoli_cov_t1, ecoli_cov_t2),
                   outcome = fifelse(startsWith(state_t2, "Detected"), "Retained", state_t2))]
for (dl in DL_SENS)                       # same outcome under each detection limit
  transitions[, (paste0("outcome_DL", dl)) := fifelse(outcome %in% c("Retained", "Missing sample"), outcome,
                                                       absence_state(expected_cov_t2, dl))]

transition_summary <- transitions[outcome != "Missing sample", .N,
                                  keyby = .(interval, arm, share_class, outcome)][
  , pct := round(100 * N / sum(N), 1), by = .(interval, arm, share_class)]
dl_sensitivity <- melt(transitions[outcome != "Missing sample"], id.vars = c("interval", "arm"),
                       measure.vars = paste0("outcome_DL", DL_SENS), variable.name = "DL", value.name = "outcome")[
  , .N, keyby = .(DL, interval, arm, outcome)][, pct := round(100 * N / sum(N), 1), by = .(DL, interval, arm)]

# Retained among informative transitions (adequate depth only)
retention <- transitions[outcome %in% c("Retained", "Not detected, adequate depth"),
                         .(informative = .N, retained = sum(outcome == "Retained")),
                         keyby = .(interval, arm, share_class)]
retention[, c("pct_retained", "ci_low", "ci_high") := c(list(round(100 * retained / informative, 1)),
                                                        lapply(binom_ci(retained, informative), function(x) round(100 * x, 1)))]


# ── 5 │ Fate of the dominant strain ────────────────────────────────────────────
dominant_fate <- rbindlist(lapply(seq_len(nrow(INTERVALS)), function(i) {
  iv <- INTERVALS[i]
  d1 <- grid[TP == iv$t1 & detected & dominant, .(participant, arm, ref)]
  f  <- merge(d1, grid[TP == iv$t2, .(participant, ref, fate = sub("^Detected", "Retained", state))],
              by = c("participant", "ref"))
  f[, interval := iv$interval]
  # what dominates at t2, and was it seen in this participant at or before t1?
  seen_before <- grid[detected & TP_DAY[as.character(TP)] <= TP_DAY[iv$t1], .(participant, ref_seen = ref)]
  t2_dom <- samples[TP == iv$t2, .(participant, t2_status = status, t2_dominant = dominant_ref)]
  f <- merge(f, t2_dom, by = "participant", all.x = TRUE)
  f[, t2_dominant_seen_before := mapply(function(p, r) r %in% seen_before[participant == p, ref_seen],
                                        participant, t2_dominant)]
}))
dominant_fate[fate == "Not detected, adequate depth", replacement_type := fcase(
  t2_status == "No E. coli strain", "No E. coli strain",
  t2_dominant_seen_before,          "Pre-existing minor strain",
  default =                         "Newly detected reference")]
dominant_fate_summary <- dominant_fate[fate != "Missing sample", .N, keyby = .(interval, arm, fate)][
  , pct := round(100 * N / sum(N), 1), by = .(interval, arm)]
replacement_summary <- dominant_fate[!is.na(replacement_type), .N, keyby = .(interval, arm, replacement_type)][
  , pct := round(100 * N / sum(N), 1), by = .(interval, arm)]


# ── 6 │ Turnover, persistence span and coexistence ─────────────────────────────
# Turnover = 1 - Jaccard of the two reference sets (pairs with strains at both time points)
turnover <- pairs[pair_type == "Strains at both",
                  .(pairs = .N, median_turnover = round(median(1 - jaccard), 3),
                    mean_turnover = round(mean(1 - jaccard), 3),
                    pct_complete_turnover = round(100 * mean(shared == 0), 1),
                    median_bray_curtis_dissimilarity = round(median(1 - bray_curtis_sim), 3)),
                  keyby = .(interval, arm)]
carriage_change <- pairs[, .N, keyby = .(interval, arm, pair_type)][, pct := round(100 * N / sum(N), 1), by = .(interval, arm)]

# Observed persistence span (days between first and last detection of a reference)
span_summary <- traj[!grepl("\\.", pattern), .N, keyby = .(arm, span_days)][, pct := round(100 * N / sum(N), 1), by = arm]

# Coexistence: >= 2 references retained together across an interval
coexistence <- transitions[outcome == "Retained", .(retained_refs = .N), by = .(participant, arm, interval)][
  , .(participants_with_2plus_retained = sum(retained_refs >= 2)), keyby = .(interval, arm)]


# ── 7 │ Save ───────────────────────────────────────────────────────────────────
save_table(grid[, .(participant, arm, ref, TP, sample_id, state, share, coverage, expected_cov)],
           "03_strain_timepoint_grid")
save_table(traj,                  "03_strain_trajectories")
save_table(trajectory_summary,    "03_trajectory_summary")
save_table(pattern_summary,       "03_trajectory_patterns")
save_table(transitions,           "03_strain_transitions")
save_table(transition_summary,    "03_transition_summary")
save_table(dl_sensitivity,        "03_transition_detection_limit_sensitivity")
save_table(retention,             "03_retention_informative_transitions")
save_table(dominant_fate,         "03_dominant_strain_fate")
save_table(dominant_fate_summary, "03_dominant_fate_summary")
save_table(replacement_summary,   "03_replacement_type_summary")
save_table(turnover,              "03_turnover_summary")
save_table(carriage_change,       "03_carriage_change_summary")
save_table(span_summary,          "03_persistence_span")
save_table(coexistence,           "03_coexistence_retained")

print(trajectory_summary); print(dominant_fate_summary); print(replacement_summary)
print(retention[share_class == ">=50%"]); print(turnover)
