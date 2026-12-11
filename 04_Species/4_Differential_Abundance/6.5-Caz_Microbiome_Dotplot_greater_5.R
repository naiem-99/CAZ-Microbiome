
#-----------------------------------------------------------------------------------
# ================================================================
# Box + dot plot — Top LEfSe D04 species
# Age: >=5 years | D-04
# ================================================================

setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater")
getwd()

library(phyloseq)
library(dplyr)
library(ggplot2)
library(scales)
library(ggpubr)
library(rstatix)

rm(list = ls()); gc()
set.seed(123)

Physeq_Species <- readRDS(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

# ── STEP 1: Subset ──────────────────────────────────────────────
ps_sub <- subset_samples(Physeq_Species,
                         Type      == "Unique"     &
                           Age_Group == ">=5 years"  &
                           TP        == "D-04")
ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)

# ── STEP 2: Relative abundance ──────────────────────────────────
ps_ra <- transform_sample_counts(ps_sub, function(x) x / sum(x))

# ── STEP 3: Species from LEfSe ──────────────────────────────────
azm_species <- c(
  "Streptococcus lutetiensis",
  "Collinsella aerofaciens",
  "Allobacillus halotolerans",
  "Collinsella sp. i05-0019-G5",
  "Streptococcus pasteurianus",
  "Flavonifractor plautii",
  "Faecalibacterium sp. 7",
  "Actinomyces viscosus",
  "Faecalibacterium sp. I3-3-33",
  "Streptococcus gallolyticus")

plc_species <- c(
  "Klebsiella pneumoniae",
  "Enterobacter cloacae",
  "Haemophilus parainfluenzae",
  "Klebsiella quasipneumoniae",
  "Enterobacter hormaechei",
  "Klebsiella variicola",
  "Candidatus Sarcina troglodytae",
  "Enterobacter roggenkampii",
  "Sutterella faecalis",
  "Veillonella parvula")

all_species <- c(azm_species, plc_species)

# ── STEP 4: Long-format data ─────────────────────────────────────
df_long <- ps_ra %>%
  psmelt() %>%
  filter(OTU %in% all_species) %>%
  mutate(
    Sp_label      = OTU,
    Treatmentcode = factor(Treatmentcode,
                           levels = c("Placebo", "Azithromycin")),
    Abundance_pct = Abundance * 100,
    LEfSe_group   = case_when(
      OTU %in% azm_species ~ "AZM-enriched",
      OTU %in% plc_species ~ "Placebo-enriched"),
    Sp_label = factor(Sp_label, levels = rev(all_species)))


missing <- setdiff(all_species, unique(df_long$OTU))
if (length(missing) > 0) {
  cat("Not found:\n")
  cat(paste(" -", missing, collapse = "\n"), "\n")
}

# ── STEP 5: Wilcoxon ─────────────────────────────────────────────
stat_test <- df_long %>%
  group_by(Sp_label) %>%
  wilcox_test(Abundance_pct ~ Treatmentcode) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  ungroup()

print(stat_test %>%
        select(Sp_label, p, p.adj, p.adj.signif) %>%
        arrange(p.adj))

# ── STEP 6: Bracket positions ────────────────────────────────────
panel_max <- df_long %>%
  group_by(Sp_label) %>%
  summarise(max_y = max(Abundance_pct, na.rm = TRUE) * 1.15,
            .groups = "drop")

stat_plot <- stat_test %>%
  left_join(panel_max, by = "Sp_label") %>%
  mutate(y.position = max_y,
         xmin       = 1,
         xmax       = 2)

# ── STEP 7: Colours ──────────────────────────────────────────────
tx_colors <- c("Placebo"      = "#00CDCD",
               "Azithromycin" = "#FF3E96")

# ── STEP 8: Plot ─────────────────────────────────────────────────
p_dot <- ggplot(df_long,
                aes(x    = Treatmentcode,
                    y    = Abundance_pct,
                    fill = Treatmentcode)) +
  
  # Boxplot
  geom_boxplot(
    width         = 0.5,
    outlier.shape = NA,
    alpha         = 0.45,
    color         = "black",
    linewidth     = 0.45) +
  
  # Jitter — uniform size, no size aesthetic
  geom_jitter(
    shape  = 21,
    size   = 3,        # fixed uniform size
    color  = "black",
    stroke = 0.3,
    alpha  = 0.80,
    width  = 0.18) +
  
  # Significance brackets
  stat_pvalue_manual(
    data       = stat_plot,
    label      = "p.adj.signif",
    tip.length = 0.01,
    hide.ns    = FALSE,
    size       = 14,
    color      = "black") +
  
  # Facet — 5 columns
  facet_wrap(~ Sp_label,
             ncol   = 5,
             scales = "free_y") +
  
  # Y axis
  scale_y_continuous(
    labels = function(x) paste0(round(x, 2), "%"),
    expand = expansion(mult = c(0.02, 0.22))) +
  
  scale_fill_manual(values = tx_colors) +
  
  labs(
    #title = "LEfSe Biomarkers at D04 — Age: >= 5 years",
    x     = NULL,
    y     = "Relative Abundance (%)",
    fill  = "Treatment") +
  
  theme_bw(base_size = 11) +
  theme(
    # Title
    plot.title         = element_text(hjust = 0.5,
                                      face = "bold",
                                      size = 15),
    # Facet strip
    strip.background   = element_rect(fill  = "grey95",
                                      color = "black",
                                      linewidth = 0.5),
    strip.text         = element_text(face = "italic",
                                      size = 20,
                                      color = "black"),
    # Panel
    panel.border       = element_rect(color = "black",
                                      fill  = NA,
                                      linewidth = 0.6),
    panel.grid.major.x = element_blank(),
    panel.grid.major.y = element_line(color    = "grey88",
                                      linetype = "dashed",
                                      linewidth = 0.4),
    panel.grid.minor   = element_blank(),
    # Axes
    axis.text.x        = element_text(size  = 22,
                                      color = "black",
                                      angle = 30,
                                      hjust = 1),
    axis.text.y        = element_text(size  = 18,
                                      color = "black"),
    axis.title.y       = element_text(face  = "bold",
                                      size  = 22),
    # Legend
    legend.position    = "top",
    legend.direction   = "horizontal",
    legend.title       = element_text(face = "bold", size = 24),
    legend.text        = element_text(size = 24),
    legend.key.size    = unit(4, "mm"),
    # Margin
    plot.margin        = margin(12, 10, 10, 10))

p_dot

# ── STEP 9: Save ─────────────────────────────────────────────────
ggsave(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/LEfSe_D04_5plus_boxplot.png",
  plot     = p_dot,
  width    = 24,
  height   = 16,
  dpi      = 1200,
  bg       = "white")

ggsave(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/LEfSe_D04_5plus_boxplot.pdf",
  plot     = p_dot,
  width    = 24,
  height   = 16,
  bg       = "white")


# ── STEP 10: Export Wilcoxon table ───────────────────────────────
write.csv(stat_test %>%select(Sp_label, group1, group2, n1, n2,
          statistic, p, p.adj, p.adj.signif),
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/Wilcox_LEfSe_D04_5plus.csv",
  row.names = FALSE)

#---------------------------------------------------------------------------------