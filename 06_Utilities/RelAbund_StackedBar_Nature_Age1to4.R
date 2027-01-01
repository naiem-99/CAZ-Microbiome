# ── Family-level stacked bar chart: age 1-4 years ─────────────────────────────

# Layout: Placebo (top), Azithromycin (bottom); facets: Day 1, Day 4, Day 180
# Stacking: top 10 families, most abundant on top

# ── Libraries ─────────────────────────────────────────────────────────────────

library(phyloseq)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
library(forcats)
library(grid)
library(gtable)

# ── Load, subset and transform ────────────────────────────────────────────────

rm(list = ls()); gc()
set.seed(123)

Physeq_family <- readRDS(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam/Physeq_family.rds"
)

# Unique samples in this age group
Unique_Sam_Phy_family <- subset_samples(
  Physeq_family,
  Type == "Unique"
)

Age_Group_1_4_Phy <- subset_samples(
  Unique_Sam_Phy_family,
  Age_Group == "1-4 years"
)

# Relative abundance (each sample sums to 1)
Age_Group_1_4_Phy <- transform_sample_counts(
  Age_Group_1_4_Phy,
  function(x) x / sum(x)
)

Age_Group_1_4_Phy <- prune_taxa(
  taxa_sums(Age_Group_1_4_Phy) > 0,
  Age_Group_1_4_Phy
)

# ── Check the factor levels before plotting ───────────────────────────────────

cat("Total samples (1-4 years):", nsamples(Age_Group_1_4_Phy), "\n")
cat("TP levels:\n");            print(table(sample_data(Age_Group_1_4_Phy)$TP))
cat("Treatmentcode levels:\n"); print(table(sample_data(Age_Group_1_4_Phy)$Treatmentcode))
cat("Age_Group levels:\n");     print(table(sample_data(Age_Group_1_4_Phy)$Age_Group))

# ── Long data frame ───────────────────────────────────────────────────────────

# OTU table with taxa as rows
otu_df <- as.data.frame(otu_table(Age_Group_1_4_Phy))
if (!taxa_are_rows(Age_Group_1_4_Phy)) otu_df <- t(otu_df)

meta_df <- data.frame(
  as.data.frame(sample_data(Age_Group_1_4_Phy)),
  stringsAsFactors = FALSE
) %>%
  rownames_to_column("SampleID") %>%
  rename(
    Timepoint = TP,
    Treatment = Treatmentcode
  )

# Join abundances with the metadata
long_df <- otu_df %>%
  as.data.frame() %>%
  rownames_to_column("Family") %>%
  pivot_longer(-Family,
               names_to  = "SampleID",
               values_to = "RelAbund") %>%
  left_join(
    meta_df %>% select(SampleID, Timepoint, Treatment),
    by = "SampleID"
  )

# ── Top 10 families, rest pooled as "Other" ───────────────────────────────────

# Rank families by mean abundance across all samples
top10_families <- long_df %>%
  group_by(Family) %>%
  summarise(MeanAbund = mean(RelAbund, na.rm = TRUE), .groups = "drop") %>%
  slice_max(order_by = MeanAbund, n = 10) %>%
  pull(Family)

long_df <- long_df %>%
  mutate(Family = if_else(Family %in% top10_families, Family, "Other"))

# ── Mean relative abundance per group ─────────────────────────────────────────

# Mean within each Family x Timepoint x Treatment cell
bar_df <- long_df %>%
  group_by(Family, Timepoint, Treatment) %>%
  summarise(MeanAbund = mean(RelAbund, na.rm = TRUE), .groups = "drop")

# Re-normalise so that each bar sums to 1
bar_df <- bar_df %>%
  group_by(Timepoint, Treatment) %>%
  mutate(MeanAbund = MeanAbund / sum(MeanAbund)) %>%
  ungroup()

# ── Factor levels and stacking order ──────────────────────────────────────────

bar_df <- bar_df %>%
  mutate(
    Timepoint = factor(
      Timepoint,
      levels = c("D-01", "D-04", "D-180"),
      labels = c("Day 1", "Day 4", "Day 180")
    ),
    Treatment = factor(
      Treatment,
      levels = c("Placebo", "Azithromycin"),
      labels = c("Placebo", "AZM")
    )
  )

# Stacking order: "Other" at the bottom, then families sorted so that the
# most abundant one is at the top
# (ggplot2 fills upward from position 1, so the highest rank is on top)
family_rank <- bar_df %>%
  filter(Family != "Other") %>%
  group_by(Family) %>%
  summarise(Total = sum(MeanAbund), .groups = "drop") %>%
  arrange(desc(Total)) %>%
  pull(Family)

family_levels <- c("Other", rev(family_rank))

bar_df <- bar_df %>%
  mutate(Family = factor(Family, levels = family_levels))

# ── Color palette ─────────────────────────────────────────────────────────────

nature_palette <- c(
  "Other"                 = "#C8C8C8",
  "Bifidobacteriaceae"    = "#5B4A8A",
  "Lachnospiraceae"       = "#C8663A",
  "Ruminococcaceae"       = "#E8A44A",
  "Bacteroidaceae"        = "#4A9A6F",
  "Prevotellaceae"        = "#3A7AB5",
  "Oscillospiraceae"      = "#78B8A0",
  "Streptococcaceae"      = "#C94040",
  "Enterobacteriaceae"    = "#7BA7D4",
  "Eubacteriaceae"        = "#8C6B3E",
  "Coriobacteriaceae"     = "#C4A882",
  "Veillonellaceae"       = "#D4888A",
  "Clostridiaceae"        = "#6B8E6B",
  "Erysipelotrichaceae"   = "#A8C4D8",
  "Lactobacillaceae"      = "#E8C87A",
  "Akkermansiaceae"       = "#9B6B9B",
  "Actinomycetaceae"      = "#6B9B8E",
  "Peptostreptococcaceae" = "#D4A86A",
  "Flavobacteriaceae"     = "#8B9B6B",
  "Peptoniphilaceae"      = "#C4826A",
  "Porphyromonadaceae"    = "#7BA8B8",
  "Corynebacteriaceae"    = "#B8A8C8",
  "Bacillaceae"           = "#A8B878"
)

# Keep only the families present in this data set
families_present <- levels(bar_df$Family)
palette_use      <- nature_palette[names(nature_palette) %in% families_present]

# Fallback colors for any unmapped family
unmapped <- setdiff(families_present, names(palette_use))
if (length(unmapped) > 0) {
  extra_cols        <- grDevices::colorRampPalette(
    c("#B0C4DE", "#DEB887", "#8FBC8F")
  )(length(unmapped))
  names(extra_cols) <- unmapped
  palette_use       <- c(palette_use, extra_cols)
}

# ── Plot ──────────────────────────────────────────────────────────────────────

p_bar <- ggplot(
  bar_df,
  aes(x = Timepoint, y = MeanAbund, fill = Family)
) +

  geom_col(
    width     = 0.62,
    color     = "white",
    linewidth = 0.20
  ) +

  facet_wrap(
    ~ Treatment,
    ncol           = 1,
    scales         = "fixed",
    strip.position = "right"
  ) +

  scale_y_continuous(
    limits = c(0, 1.002),
    breaks = seq(0, 1, 0.25),
    labels = scales::percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))
  ) +

  scale_fill_manual(
    values = palette_use,
    name   = "Family",
    # Legend order: most abundant at the top, Other at the bottom
    breaks = rev(family_levels)
  ) +

  labs(
    x     = NULL,
    y     = "Relative Abundance",
    title = "Relative Abundance at Family Level — Age: 1–4 years"
  ) +

  theme_classic(base_size = 12) +
  theme(
    text               = element_text(family = "sans"),

    plot.title         = element_text(
      size   = 13, face = "bold",
      hjust  = 0.5,
      margin = margin(b = 8)
    ),

    strip.text         = element_text(
      face   = "bold", size = 11,
      angle  = 270, vjust = 0.5, hjust = 0.5
    ),
    strip.background   = element_rect(
      fill      = "#F0F0F0",
      color     = "#333333",
      linewidth = 0.8
    ),
    strip.placement    = "outside",

    panel.border       = element_rect(
      color     = "#333333",
      fill      = NA,
      linewidth = 0.8
    ),
    panel.background   = element_rect(fill = "white"),
    plot.background    = element_rect(fill = "white", color = NA),

    axis.text.x        = element_text(
      size = 11, color = "#1A1A1A",
      margin = margin(t = 4)
    ),
    axis.text.y        = element_text(size = 10, color = "#1A1A1A"),
    axis.title.y       = element_text(
      size   = 11, face = "bold",
      angle  = 90,
      margin = margin(r = 8)
    ),
    axis.ticks         = element_line(color = "#333333", linewidth = 0.4),
    axis.ticks.length  = unit(2.5, "pt"),

    panel.spacing      = unit(1.0, "cm"),

    legend.position    = "right",
    legend.title       = element_text(face = "bold", size = 10),
    legend.text        = element_text(size = 9, face = "italic"),
    legend.key.size    = unit(4.5, "mm"),
    legend.key         = element_rect(color = "white", linewidth = 0.3),
    legend.spacing.y   = unit(1, "mm"),
    legend.margin      = margin(l = 6),

    plot.margin        = margin(12, 10, 10, 10)
  ) +

  guides(
    fill = guide_legend(
      ncol          = 1,
      reverse       = FALSE,
      override.aes  = list(color = "white", linewidth = 0.2)
    )
  )

print(p_bar)

# ── Recolor the facet strips ──────────────────────────────────────────────────

g <- ggplotGrob(p_bar)

strip_idx <- grep("^strip", g$layout$name)

# Placebo = warm grey, Azithromycin = muted teal
strip_fills <- c("#E8E8E8", "#2E7D6A")
strip_txt   <- c("#1A1A1A", "#FFFFFF")

for (i in seq_along(strip_idx)) {
  j          <- strip_idx[i]
  strip_grob <- g$grobs[[j]]

  # Strip background
  rect_idx <- which(sapply(
    strip_grob$children,
    function(x) inherits(x, "rect") || inherits(x, "roundrect")
  ))
  if (length(rect_idx) > 0) {
    strip_grob$children[[rect_idx[1]]]$gp$fill <- strip_fills[i]
  }

  # Strip text, in contrast to the background
  txt_idx <- which(sapply(
    strip_grob$children,
    function(x) inherits(x, "titleGrob") || inherits(x, "text")
  ))
  if (length(txt_idx) > 0) {
    strip_grob$children[[txt_idx[1]]]$children[[1]]$gp$col <- strip_txt[i]
  }

  g$grobs[[j]] <- strip_grob
}

# ── Save ──────────────────────────────────────────────────────────────────────

out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/Previous_Ana/2.Differ-Age/"

grid.newpage()
grid.draw(g)

png(
  filename = paste0(out_dir, "RelAbund_StackedBar_Nature_1to4years.png"),
  width    = 3800,
  height   = 3400,
  res      = 300,
  bg       = "white"
)
grid.newpage()
grid.draw(g)
dev.off()

cairo_pdf(
  filename = paste0(out_dir, "RelAbund_StackedBar_Nature_1to4years.pdf"),
  width    = 12.5,
  height   = 11.0
)
grid.newpage()
grid.draw(g)
dev.off()

cat("Saved to:", out_dir, "\n")
