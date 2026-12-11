#title:  05_publication_plots.R | final figures (PDF + 600 dpi PNG in Plots/)
#input:  Tables/00_* to 04_* written by scripts 00-04
#output: Plots/Fig1 ... Fig7 (.pdf and .png)
#
# Colours (validated for colour-vision deficiency in _setup.R):
#   arms        Placebo blue, Azithromycin orange - the same in every figure
#   strain fate blue = detected/retained, red = not detected with adequate depth,
#               grey = not detected but depth too low to tell (uninformative)
#
# Figures
#   Fig1 Study design: samples per participant and time point; sequencing depth
#   Fig2 StrainGR metrics depend on coverage (callable genome, SNP rate, multi-allelic, gaps)
#   Fig3 E. coli detection, abundance and strain richness by arm and time point
#   Fig4 Fate of each participant's baseline dominant reference (persistence heatmap)
#   Fig5 Within-host vs between-host similarity; coverage dependence; SNP-summary concordance
#   Fig6 Persistence vs replacement: dominant-strain fate, retention by share, trajectories
#   Fig7 Treatment effects (mixed models, BH-adjusted)


# ── 1 │ Setup ──────────────────────────────────────────────────────────────────
source("R/_setup.R")
suppressPackageStartupMessages(library(patchwork))

samples   <- read_table("00_samples")
strains   <- read_table("00_strains")
diversity <- read_table("01_sample_strain_diversity")
sharing   <- read_table("02_reference_sharing_within_vs_between")
share_cov <- read_table("02_reference_sharing_by_coverage")
conc      <- read_table("02_snp_concordance_pairs_all_thresholds")
between   <- read_table("02_between_host_same_reference_pairs")
grid      <- read_table("03_strain_timepoint_grid")
dom_fate  <- read_table("03_dominant_fate_summary")
retention <- read_table("03_retention_informative_transitions")
traj      <- read_table("03_trajectory_summary")
contrasts <- read_table("04_treatment_contrasts")
sens      <- read_table("04_sensitivity_analyses")

scale_arm <- function(aes = c("colour", "fill")) scale_discrete_manual(aes, values = COL_ARM, name = NULL)
dodge     <- position_dodge(width = 0.5)
pct_lab   <- function(x) paste0(x, "%")
TP_LAB    <- c(D1 = "Day 1", D4 = "Day 4", D180 = "Day 180")
IV_LAB    <- c("D1-D4" = "Day 1 → 4", "D4-D180" = "Day 4 → 180", "D1-D180" = "Day 1 → 180")

# Facet label "Placebo (n = 126)", kept in ARM_LEVELS order (Placebo first)
arm_n_label <- function(dt) {
  n    <- dt[, .(n = uniqueN(participant)), keyby = arm]
  labs <- setNames(paste0(n$arm, " (n = ", n$n, ")"), n$arm)
  factor(labs[as.character(dt$arm)], labs)
}

# E. coli relative abundance can be 0: add the same pseudocount as model M2 (script 04)
ECOLI_PSEUDO <- min(samples$ecoli_pct[samples$ecoli_pct > 0], na.rm = TRUE) / 2


# ── 2 │ Fig1 Study design ──────────────────────────────────────────────────────
cells <- CJ(participant = unique(samples$participant), TP = factor(TP_LEVELS, TP_LEVELS))
cells <- merge(cells, samples[, .(participant, TP, status, n_strains)], by = c("participant", "TP"), all.x = TRUE)
cells <- merge(cells, unique(samples[, .(participant, arm)]), by = "participant")
cells[, cell := fcase(is.na(status), "No sample", status == "StrainGR incomplete", "StrainGR incomplete",
                      n_strains == 0, "No E. coli strain", n_strains == 1, "1 strain",
                      n_strains == 2, "2 strains", default = "3+ strains")]
cells[, cell := factor(cell, names(COL_NSTRAIN))]
order_p <- cells[, .(score = sum(as.integer(cell))), by = participant][order(-score)]$participant
cells[, participant := factor(participant, order_p)]
cells[, arm_lab := arm_n_label(cells)]

f1a <- ggplot(cells, aes(participant, TP, fill = cell)) +
  geom_tile(colour = NA) +
  facet_wrap(~ arm_lab, ncol = 1, scales = "free_x") +
  scale_y_discrete(limits = rev(TP_LEVELS), labels = TP_LAB) +
  scale_fill_manual(values = COL_NSTRAIN, name = "Sample", drop = FALSE) +
  labs(x = "Participants (ordered by number of strains)", y = NULL) +
  theme_pub() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major = element_blank(),
                      legend.key = element_rect(colour = "#c2c2c2", linewidth = 0.2))

f1b <- ggplot(samples, aes(TP, depth / 1e6, colour = arm)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, position = dodge, linewidth = 0.3) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.5), size = 0.3, alpha = 0.35) +
  scale_y_log10() + scale_x_discrete(labels = TP_LAB) + scale_arm("colour") +
  labs(x = NULL, y = "Classified reads (millions, log scale)") + theme_pub()

save_figure(f1a / f1b + plot_layout(heights = c(1.1, 1)) + plot_annotation(tag_levels = "A"),
            "Fig1_study_design", 180, 150)


# ── 3 │ Fig2 StrainGR metrics vs coverage ──────────────────────────────────────
metric_panel <- function(y, ylab, trans = "identity") {
  ggplot(strains, aes(coverage, .data[[y]])) +
    geom_vline(xintercept = c(DL_PRIMARY, COV_SNP_PRIMARY), linetype = "dashed", colour = "#9e9e9e", linewidth = 0.3) +
    geom_point(size = 0.5, alpha = 0.3, colour = "#2370cd") +
    geom_smooth(method = "loess", formula = y ~ x, se = FALSE, colour = "#191919", linewidth = 0.5) +
    scale_x_log10() + scale_y_continuous(transform = trans) +
    labs(x = "Strain coverage (x, log scale)", y = ylab) + theme_pub()
}
strains[, gap_kb := gapLength / 1000]
f2 <- metric_panel("callablePct", "Callable genome (%)") + metric_panel("snpPct", "SNPs vs reference (%)", "sqrt") +
      metric_panel("multiPct", "Multi-allelic positions (%)", "sqrt") + metric_panel("gap_kb", "Gap length (kb)") +
      plot_annotation(tag_levels = "A", theme = theme_pub(),
                      caption = "Dashed lines: 0.2x (non-detection informative above it) and 1x (SNP metrics compared above it).")
save_figure(f2, "Fig2_strain_metrics_vs_coverage", 180, 130)


# ── 4 │ Fig3 Detection, abundance, richness ────────────────────────────────────
det <- samples[, .(x = sum(gst_detected == 1), n = .N), by = .(TP, arm)]
det[, c("lo", "hi") := binom_ci(x, n)][, pct := 100 * x / n]
f3a <- ggplot(det, aes(TP, pct, colour = arm)) +
  geom_errorbar(aes(ymin = 100 * lo, ymax = 100 * hi), width = 0, position = dodge, linewidth = 0.4) +
  geom_point(size = 2, position = dodge) +
  scale_x_discrete(labels = TP_LAB) + scale_y_continuous(labels = pct_lab, limits = c(50, 100)) + scale_arm("colour") +
  labs(x = NULL, y = "E. coli strain detected\n(% samples, 95% CI)") + theme_pub()

f3b <- ggplot(samples, aes(TP, ecoli_pct + ECOLI_PSEUDO, colour = arm)) +
  geom_boxplot(outlier.shape = NA, width = 0.5, position = dodge, linewidth = 0.3) +
  geom_point(position = position_jitterdodge(jitter.width = 0.15, dodge.width = 0.5), size = 0.3, alpha = 0.35) +
  scale_y_log10(labels = function(x) paste0(x, "%")) + scale_x_discrete(labels = TP_LAB) + scale_arm("colour") +
  labs(x = NULL, y = "E. coli relative abundance\n(Kraken, log scale)") +
  theme_pub() + theme(legend.position = "none")              # same arm colours as panel A

rich <- diversity[status == "Strain(s) detected", .N, by = .(TP, arm, k = fifelse(n_strains >= 3, "3+ strains", paste(n_strains, fifelse(n_strains == 1, "strain", "strains"))))]
rich[, `:=`(pct = 100 * N / sum(N), k = factor(k, c("3+ strains", "2 strains", "1 strain"))), by = .(TP, arm)]
f3c <- ggplot(rich, aes(arm, pct, fill = k)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
  facet_wrap(~ TP, labeller = as_labeller(TP_LAB)) +
  scale_fill_manual(values = COL_NSTRAIN[c("3+ strains", "2 strains", "1 strain")], name = NULL) +
  scale_y_continuous(labels = pct_lab) +
  labs(x = NULL, y = "Samples with E. coli (%)") + theme_pub() + theme(axis.text.x = element_text(angle = 30, hjust = 1))

rc <- diversity[status == "Strain(s) detected", .(mean = mean(n_strains), se = sd(n_strains) / sqrt(.N), n = .N),
                by = .(cls = cov_class(ecoli_cov))]
f3d <- ggplot(rc, aes(cls, mean)) +
  geom_errorbar(aes(ymin = mean - 1.96 * se, ymax = mean + 1.96 * se), width = 0, colour = "#2370cd") +
  geom_point(size = 2, colour = "#2370cd") +
  geom_text(aes(label = paste0("n=", n), y = mean + 1.96 * se + 0.15), size = 2.2, colour = "#666666") +
  labs(x = "Total E. coli coverage of the sample", y = "Strains per sample\n(mean, 95% CI)") + theme_pub()

n_zero <- samples[ecoli_pct == 0, .N]
save_figure((f3a + f3b) / (f3c + f3d) +
              plot_annotation(tag_levels = "A", theme = theme_pub(),
                              caption = sprintf("B: %d samples with no E. coli reads are drawn at the pseudocount (%.2g%%), as in model M2.",
                                                n_zero, ECOLI_PSEUDO)),
            "Fig3_detection_abundance_richness", 180, 140)


# ── 5 │ Fig4 Baseline dominant reference: persistence heatmap ─────────────────
base_dom <- samples[TP == "D1" & !is.na(dominant_ref), .(participant, ref = dominant_ref)]
hm <- merge(grid, base_dom, by = c("participant", "ref"))
STATE_COL <- c("Detected, dominant" = COL_FATE[[1]], "Detected, minor" = COL_FATE[[2]],
               "Not detected, adequate depth" = COL_FATE[[3]], "Not detected, low depth" = COL_FATE[[4]],
               "Missing sample" = "#ffffff")
hm[, state := factor(state, names(STATE_COL))]
ord <- dcast(hm[, .(participant, TP, s = as.integer(state))], participant ~ TP, value.var = "s")[order(D4, D180)]$participant
hm[, `:=`(participant = factor(participant, ord), arm_lab = arm_n_label(hm))]
f4 <- ggplot(hm, aes(participant, TP, fill = state)) +
  geom_tile(colour = NA) +
  facet_wrap(~ arm_lab, ncol = 1, scales = "free_x") +
  scale_y_discrete(limits = rev(TP_LEVELS), labels = TP_LAB) +
  scale_fill_manual(values = STATE_COL, name = "Baseline dominant reference", drop = FALSE) +
  labs(x = "Participants with an E. coli strain at day 1", y = NULL,
       caption = "Same reference genome = reference-level continuity, not proof of the same strain (no straingr compare data).") +
  theme_pub() + theme(axis.text.x = element_blank(), axis.ticks.x = element_blank(), panel.grid.major = element_blank(),
                      legend.key = element_rect(colour = "#c2c2c2", linewidth = 0.2)) +
  guides(fill = guide_legend(nrow = 2))
save_figure(f4, "Fig4_baseline_strain_persistence_heatmap", 180, 90)


# ── 6 │ Fig5 Similarity ────────────────────────────────────────────────────────
sharing[, interval := factor(interval, INTERVALS$interval)]
f5a <- ggplot(sharing, aes(interval, colour = arm)) +
  geom_linerange(aes(ymin = between_host_mean_jaccard, ymax = within_host_mean_jaccard), position = dodge, linewidth = 0.4) +
  geom_point(aes(y = within_host_mean_jaccard), size = 2, position = dodge) +
  geom_point(aes(y = between_host_mean_jaccard), size = 2, shape = 21, fill = "white", position = dodge) +
  geom_text(aes(y = within_host_mean_jaccard + 0.012, label = paste0("p=", perm_p)), size = 2.2,
            position = dodge, show.legend = FALSE) +
  scale_x_discrete(labels = IV_LAB) + scale_arm("colour") +
  labs(x = NULL, y = "Mean Jaccard similarity\nof reference sets",
       subtitle = "Filled: same participant; open: other participants (chance)") + theme_pub()

share_cov[, cov_pair_class := factor(cov_pair_class, c("<0.5x", "0.5-2x", ">=2x"))]
f5b <- ggplot(share_cov, aes(cov_pair_class, pct_sharing_any_reference)) +
  geom_col(width = 0.6, fill = "#2370cd") +
  geom_text(aes(label = paste0("n=", pairs)), vjust = -0.4, size = 2.2, colour = "#666666") +
  facet_wrap(~ interval, labeller = as_labeller(IV_LAB)) +
  scale_y_continuous(labels = pct_lab, expand = expansion(mult = c(0, 0.12))) +
  labs(x = "Lower E. coli coverage of the two samples", y = "Pairs sharing ≥1 reference") + theme_pub()

w <- conc[coverage_threshold == COV_SNP_PRIMARY & !is.na(percentile), .(group = "Same participant", delta = delta_snpPct)]
b <- between[min_cov >= COV_SNP_PRIMARY & ref %in% conc[coverage_threshold == COV_SNP_PRIMARY & !is.na(percentile), ref],
             .(group = "Different participants", delta = delta_snpPct)]
wb <- rbind(w, b)[, group := factor(group, c("Same participant", "Different participants"))]
wb_n <- wb[, .N, keyby = group]
f5c <- ggplot(wb, aes(group, delta)) +
  geom_jitter(width = 0.15, size = 0.6, alpha = 0.4, colour = "#2370cd") +
  stat_summary(fun = median, geom = "crossbar", width = 0.5, linewidth = 0.3, colour = "#191919") +
  scale_x_discrete(labels = function(g) paste0(g, " (n = ", wb_n$N[match(g, wb_n$group)], ")")) +
  scale_y_sqrt() +
  labs(x = "Pairs of strain calls with the same reference (both ≥1x)", y = "|Difference in SNP rate| (%)") + theme_pub()

save_figure(f5a / f5b / f5c + plot_annotation(tag_levels = "A"), "Fig5_within_vs_between_host_similarity", 180, 200)


# ── 7 │ Fig6 Persistence vs replacement ────────────────────────────────────────
dom_fate[, `:=`(fate = factor(fate, rev(names(COL_FATE))), interval = factor(interval, INTERVALS$interval))]
f6a <- ggplot(dom_fate, aes(arm, pct, fill = fate)) +
  geom_col(width = 0.7, colour = "white", linewidth = 0.3) +
  facet_wrap(~ interval, labeller = as_labeller(IV_LAB)) +
  scale_fill_manual(values = COL_FATE, name = "Dominant reference at the later time point", breaks = names(COL_FATE)) +
  scale_y_continuous(labels = pct_lab) +
  labs(x = NULL, y = "Participants (%)") + theme_pub() +
  guides(fill = guide_legend(nrow = 2, title.position = "top")) +           # title above: legend fits under panel A
  theme(axis.text.x = element_text(angle = 30, hjust = 1))

retention[, share_class := factor(share_class, SHARE_LABELS)]
f6b <- ggplot(retention[interval == "D1-D4"], aes(share_class, pct_retained, colour = arm)) +
  geom_errorbar(aes(ymin = ci_low, ymax = ci_high), width = 0, position = dodge, linewidth = 0.4) +
  geom_point(size = 2, position = dodge) +
  geom_text(aes(y = -9, label = informative), size = 2.2, position = dodge, show.legend = FALSE) +
  scale_y_continuous(labels = pct_lab, breaks = seq(0, 100, 25)) + scale_arm("colour") +
  labs(x = "Share of the E. coli population at day 1", y = "Reference detected again at day 4\n(informative pairs, 95% CI)",
       subtitle = "Numbers: informative pairs") +
  theme_pub() + theme(legend.position = "none")              # arm colours: legend under panel C

traj[, trajectory := factor(trajectory, traj[, sum(N), by = trajectory][order(V1)]$trajectory)]
f6c <- ggplot(traj, aes(pct, trajectory, fill = arm)) +
  geom_col(position = position_dodge(width = 0.75, reverse = TRUE), width = 0.7) +   # Placebo bar on top
  scale_fill_manual(values = COL_ARM, name = NULL) + scale_x_continuous(labels = pct_lab) +
  labs(x = "Participant x reference series (% per arm)", y = NULL) + theme_pub()

# free(): the long labels of panel C must not push panel A to the right
save_figure((f6a | f6b) / free(f6c) + plot_annotation(tag_levels = "A") + plot_layout(heights = c(1.2, 1)),
            "Fig6_persistence_vs_replacement", 180, 160)


# ── 8 │ Fig7 Treatment effects ─────────────────────────────────────────────────
fp <- rbind(contrasts[family == "primary"],
            sens[outcome == "M3 not coverage-adjusted" & type == "difference in change"], fill = TRUE)
# Row label = outcome + comparison, e.g. "E. coli strain detected, change D1 to D4"
fp[, what := sub("^M[0-9] ", "", outcome)]
fp[outcome == "M3 not coverage-adjusted", what := "strain richness, NOT coverage-adjusted"]
fp[, what := paste0(toupper(substr(what, 1, 1)), substring(what, 2))]
fp[, when := fcase(grepl("D4 - D1", contrast),   ", change D1 to D4",
                   grepl("D180 - D1", contrast), ", change D1 to D180",
                   grepl("D1-D4$", contrast),    ", D1 to D4",
                   grepl("D1-D180$", contrast),  ", D1 to D180",
                   default = "")]
fp[, `:=`(label = factor(paste0(what, when), rev(unique(paste0(what, when)))),
          kind  = fifelse(is.na(q_BH), "Sensitivity analysis", "Primary analysis"),
          ci    = sprintf("%.2f (%.2f-%.2f)", estimate, lo, hi),
          txt   = fifelse(is.na(q_BH), sprintf("p = %.2g", p.value), sprintf("q = %.2g", q_BH)))]

f7_ci <- ggplot(fp, aes(estimate, label)) +
  geom_vline(xintercept = 1, colour = "#c2c2c2") +
  geom_errorbar(aes(xmin = lo, xmax = hi), width = 0, linewidth = 0.4, colour = "#191919", orientation = "y") +
  geom_point(aes(shape = kind), size = 2, fill = "white", colour = "#191919") +
  scale_x_log10(breaks = c(0.1, 0.2, 0.5, 1, 2, 5, 10, 20), labels = function(x) format(x, drop0trailing = TRUE)) +
  scale_shape_manual(values = c("Primary analysis" = 16, "Sensitivity analysis" = 21), name = NULL) +
  labs(x = "Azithromycin vs Placebo (ratio, log scale; 95% CI)", y = NULL) + theme_pub()

# Text columns: ratio (95% CI) and q (BH-adjusted) or p (sensitivity rows)
f7_txt <- ggplot(fp, aes(y = label)) +
  geom_text(aes(x = 0, label = ci),  size = 2.3, hjust = 0, colour = "#191919") +
  geom_text(aes(x = 1, label = txt), size = 2.3, hjust = 0, colour = "#666666") +
  scale_x_continuous(limits = c(0, 1.6), breaks = c(0, 1), labels = c("Ratio (95% CI)", "q or p"),
                     position = "top", expand = c(0, 0)) +
  theme_void(base_size = 8) + theme(axis.text.x.top = element_text(hjust = 0, colour = "#191919", face = "bold"))

f7 <- f7_ci + f7_txt + plot_layout(widths = c(1, 0.42)) +
  plot_annotation(theme = theme_pub(), caption = paste0(
    "Ratios: odds ratio (detection, retention, sharing), cumulative odds ratio (richness), ratio of fold changes (abundance).\n",
    "Change = difference between arms in the change from day 1. q = Benjamini-Hochberg (primary family); p = unadjusted."))
save_figure(f7, "Fig7_treatment_effects_forest", 180, 95)

cat("Figures written to", normalizePath(OUT$plots), "\n")
