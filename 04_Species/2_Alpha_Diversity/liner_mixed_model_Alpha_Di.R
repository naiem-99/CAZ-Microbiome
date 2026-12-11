#JUST TO SEE

library(lme4)
library(lmerTest)

Alpha_merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Alpha_merged_Meta_estimate_richness.csv", check.names = FALSE)

# Ensure factors are set up correctly
Alpha_merged_Meta$TP            <- factor(Alpha_merged_Meta$TP, levels = c("D-01", "D-04", "D-180"))
Alpha_merged_Meta$Treatmentcode <- factor(Alpha_merged_Meta$Treatmentcode, levels = c("Placebo", "Azithromycin"))
Alpha_merged_Meta$CAZ_HH        <- factor(Alpha_merged_Meta$CAZ_HH)
library(rlang)

# ── Shannon diversity ──────────────────────────────────────────────
library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(dplyr)

# ── Ensure factor order ─────────────────────────────────────────────
Alpha_merged_Meta$Treatmentcode <- factor(Alpha_merged_Meta$Treatmentcode,
                                          levels = c("Placebo", "Azithromycin"))
Alpha_merged_Meta$TP <- factor(Alpha_merged_Meta$TP,
                               levels = c("D-01", "D-04", "D-180"))
Alpha_merged_Meta$CAZ_HH <- factor(Alpha_merged_Meta$CAZ_HH)

# ── Fit the mixed model ──────────────────────────────────────────────
mod_shannon <- lmer(Shannon ~ TP * Treatmentcode + (1 | CAZ_HH),
                    data = Alpha_merged_Meta)

summary(mod_shannon)
anova(mod_shannon)

# ── Pairwise Placebo vs Azithromycin contrasts, within each TP ──────
emm_contrasts <- emmeans(mod_shannon, pairwise ~ Treatmentcode | TP,adjust = "tukey")$contrasts %>%as.data.frame()

emm_contrasts

# ── Build a stat.test-style dataframe for stat_pvalue_manual ────────
# Use wilcox_test purely as a scaffold to get correct xmin/xmax/y.position
# per facet, then overwrite p-values with the lmer/emmeans results
stat.test_Shannon <- Alpha_merged_Meta %>%
  group_by(TP) %>%
  wilcox_test(Shannon ~ Treatmentcode) %>%
  add_xy_position(x = "Treatmentcode") %>%
  ungroup() %>%
  arrange(TP) %>%
  mutate(
    p.adj = emm_contrasts$p.value[match(TP, emm_contrasts$TP)],
    p.adj.signif = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  )

stat.test_Shannon

# ── Plot ──────────────────────────────────────────────────────────────
plot_Shannon <- ggplot(
  Alpha_merged_Meta,
  aes(x = Treatmentcode, y = Shannon, fill = Treatmentcode)) +
  geom_jitter(
    aes(fill = Treatmentcode),
    color = "black", width = 0.15, size = 1.8,
    alpha = 0.85, shape = 21, stroke = 0.4) +
  geom_boxplot(
    width = 0.55, outlier.shape = NA,
    color = "black", alpha = 0.5) +
  facet_wrap(~TP, nrow = 1) +
  scale_fill_manual(values = c("Placebo" = "#648FFF",
                               "Azithromycin" = "#EE6AA7")) +
  stat_pvalue_manual(
    stat.test_Shannon,
    label      = "p.adj.signif",
    tip.length = 0.01,
    hide.ns    = FALSE,
    size       = 5) +
  labs(title = "Shannon", x = NULL, y = "Shannon Index") +
  theme_bw(base_size = 12) +
  theme(
    panel.spacing     = unit(0.6, "lines"),
    axis.text.x       = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y       = element_text(size = 10),
    axis.title        = element_text(size = 11),
    strip.background  = element_rect(fill = "grey90", color = "black"),
    strip.text        = element_text(face = "bold", size = 11),
    plot.title        = element_text(hjust = 0.5, face = "bold", size = 12),
    legend.position   = "none",
    panel.grid.major  = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor  = element_line(color = "grey92", linewidth = 0.2))

plot_Shannon

ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/1.Alpha_Diversity_Overall/alpha_diversity_plot_Shannon_lmm.png",
       plot = plot_Shannon, width = 7.8, height = 7.8, dpi = 800)



#--------------- no wilcox----------------------------
#https://github.com/lhsnam/longitudinal_microbiome_2023/tree/main/R%20files

library(lme4)
library(lmerTest)
library(emmeans)
library(ggplot2)
library(ggpubr)
library(dplyr)

# ── Ensure factor order ─────────────────────────────────────────────
Alpha_merged_Meta$Treatmentcode <- factor(Alpha_merged_Meta$Treatmentcode,
                                          levels = c("Placebo", "Azithromycin"))
Alpha_merged_Meta$TP <- factor(Alpha_merged_Meta$TP,
                               levels = c("D-01", "D-04", "D-180"))
Alpha_merged_Meta$CAZ_HH <- factor(Alpha_merged_Meta$CAZ_HH)

# ── Fit the mixed model ──────────────────────────────────────────────
mod_shannon <- lmer(Shannon ~ TP * Treatmentcode + (1 | CAZ_HH),
                    data = Alpha_merged_Meta)

summary(mod_shannon)
anova(mod_shannon)

# ── Pairwise Placebo vs Azithromycin contrasts, within each TP ──────
emm_contrasts <- emmeans(mod_shannon, pairwise ~ Treatmentcode | TP,
                         adjust = "tukey")$contrasts %>%
  as.data.frame()

emm_contrasts

# ── Build bracket positions manually (no wilcox_test) ────────────────
# x = 1 is Placebo, x = 2 is Azithromycin within each facet
y_max_by_TP <- Alpha_merged_Meta %>%
  group_by(TP) %>%
  summarise(y.position = max(Shannon, na.rm = TRUE) * 1.05, .groups = "drop")

stat.test_Shannon <- emm_contrasts %>%
  left_join(y_max_by_TP, by = "TP") %>%
  mutate(
    group1 = "Placebo",
    group2 = "Azithromycin",
    p.adj  = p.value,
    p.adj.signif = case_when(
      p.adj < 0.001 ~ "***",
      p.adj < 0.01  ~ "**",
      p.adj < 0.05  ~ "*",
      TRUE          ~ "ns"
    )
  ) %>%
  dplyr::select(TP, group1, group2, p.adj, p.adj.signif, y.position)

stat.test_Shannon

# ── Plot ──────────────────────────────────────────────────────────────
plot_Shannon <- ggplot(
  Alpha_merged_Meta,
  aes(x = Treatmentcode, y = Shannon, fill = Treatmentcode)) +
  geom_jitter(
    aes(fill = Treatmentcode),
    color = "black", width = 0.15, size = 1.8,
    alpha = 0.85, shape = 21, stroke = 0.4) +
  geom_boxplot(
    width = 0.55, outlier.shape = NA,
    color = "black", alpha = 0.5) +
  facet_wrap(~TP, nrow = 1) +
  scale_fill_manual(values = c("Placebo" = "#648FFF",
                               "Azithromycin" = "#EE6AA7")) +
  stat_pvalue_manual(
    stat.test_Shannon,
    label      = "p.adj.signif",
    xmin       = "group1",
    xmax       = "group2",
    y.position = "y.position",
    tip.length = 0.01,
    hide.ns    = FALSE,
    size       = 5) +
  labs(title = "Shannon", x = NULL, y = "Shannon Index") +
  theme_bw(base_size = 12) +
  theme(
    panel.spacing     = unit(0.6, "lines"),
    axis.text.x       = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y       = element_text(size = 10),
    axis.title        = element_text(size = 11),
    strip.background  = element_rect(fill = "grey90", color = "black"),
    strip.text        = element_text(face = "bold", size = 11),
    plot.title        = element_text(hjust = 0.5, face = "bold", size = 12),
    legend.position   = "none",
    panel.grid.major  = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor  = element_line(color = "grey92", linewidth = 0.2))

plot_Shannon

ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/1.Alpha_Diversity_Overall/alpha_diversity_plot_Shannon_lmm.png",
       plot = plot_Shannon, width = 7.8, height = 7.8, dpi = 800)
