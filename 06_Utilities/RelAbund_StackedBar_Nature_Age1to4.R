# ============================================================
# [SB1] Relative Abundance Stacked Bar Chart — Family Level
# [SB1] Age Group : 1-4 years
# [SB1] Layout    : Placebo (top) | AZM (bottom)
# [SB1] Facets    : Day 1 | Day 4 | Day 180
# [SB1] Style     : Nature-journal publication quality
# [SB1] Stacking  : Top 10 families; most abundant ON TOP
# ============================================================

# [SB1] ── Libraries ─────────────────────────────────────────
library(phyloseq)       # [SB1] phyloseq objects
library(dplyr)          # [SB1] data wrangling
library(tidyr)          # [SB1] pivot_longer
library(tibble)         # [SB1] rownames_to_column
library(ggplot2)        # [SB1] plotting engine
library(forcats)        # [SB1] factor helpers
library(grid)           # [SB1] grid drawing
library(gtable)         # [SB1] gtable strip recolor

# [SB1] ── Environment ───────────────────────────────────────
rm(list = ls()); gc()   # [SB1] clean slate
set.seed(123)           # [SB1] reproducibility

# ============================================================
# [SB1] STEP 1 — Load, subset, transform
# ============================================================

# [SB1] Load raw family-level phyloseq object
Physeq_family <- readRDS(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam/Physeq_family.rds"
)

# [SB1] Keep only "Unique" sample type
Unique_Sam_Phy_family <- subset_samples(
  Physeq_family,
  Type == "Unique"
)

# [SB1] Subset to Age Group 1-4 years
Age_Group_1_4_Phy <- subset_samples(
  Unique_Sam_Phy_family,
  Age_Group == "1-4 years"
)

# [SB1] Convert to relative abundance (each sample sums to 1)
Age_Group_1_4_Phy <- transform_sample_counts(
  Age_Group_1_4_Phy,
  function(x) x / sum(x)
)

# [SB1] Prune zero-sum taxa after subsetting
Age_Group_1_4_Phy <- prune_taxa(
  taxa_sums(Age_Group_1_4_Phy) > 0,
  Age_Group_1_4_Phy
)

# ============================================================
# [SB1] DIAGNOSTIC — verify exact levels before plotting
# ============================================================
cat("Total samples (1-4 years):", nsamples(Age_Group_1_4_Phy), "\n")
cat("TP levels:\n");            print(table(sample_data(Age_Group_1_4_Phy)$TP))
cat("Treatmentcode levels:\n"); print(table(sample_data(Age_Group_1_4_Phy)$Treatmentcode))
cat("Age_Group levels:\n");     print(table(sample_data(Age_Group_1_4_Phy)$Age_Group))

# ============================================================
# [SB1] STEP 2 — Melt to long data frame
# ============================================================

# [SB1] Extract OTU table; ensure taxa are rows
otu_df <- as.data.frame(otu_table(Age_Group_1_4_Phy))
if (!taxa_are_rows(Age_Group_1_4_Phy)) otu_df <- t(otu_df)

# [SB1] Extract metadata as plain data.frame
meta_df <- data.frame(
  as.data.frame(sample_data(Age_Group_1_4_Phy)),
  stringsAsFactors = FALSE
) %>%
  rownames_to_column("SampleID") %>%
  rename(
    Timepoint = TP,            # [SB1] adjust if column name differs
    Treatment = Treatmentcode  # [SB1] adjust if column name differs
  )

# [SB1] Pivot OTU to long format and join metadata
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

# ============================================================
# [SB1] STEP 3 — Select Top 10 families; pool rest as "Other"
# ============================================================

# [SB1] Rank families by mean abundance across ALL samples
top10_families <- long_df %>%
  group_by(Family) %>%
  summarise(MeanAbund = mean(RelAbund, na.rm = TRUE), .groups = "drop") %>%
  slice_max(order_by = MeanAbund, n = 10) %>%
  pull(Family)

# [SB1] Recode any family outside top 10 as "Other"
long_df <- long_df %>%
  mutate(Family = if_else(Family %in% top10_families, Family, "Other"))

# ============================================================
# [SB1] STEP 4 — Mean relative abundance per group
# ============================================================

# [SB1] Average within each Family × Timepoint × Treatment cell
bar_df <- long_df %>%
  group_by(Family, Timepoint, Treatment) %>%
  summarise(MeanAbund = mean(RelAbund, na.rm = TRUE), .groups = "drop")

# [SB1] Re-normalise so each bar sums exactly to 1
bar_df <- bar_df %>%
  group_by(Timepoint, Treatment) %>%
  mutate(MeanAbund = MeanAbund / sum(MeanAbund)) %>%
  ungroup()

# ============================================================
# [SB1] STEP 5 — Factor levels for order and labels
# ============================================================

# [SB1] Timepoint order D-01 → D-04 → D-180
bar_df <- bar_df %>%
  mutate(
    Timepoint = factor(
      Timepoint,
      levels = c("D-01", "D-04", "D-180"),    # [SB1] update if TP values differ
      labels = c("Day 1", "Day 4", "Day 180")
    ),
    Treatment = factor(
      Treatment,
      levels = c("Placebo", "Azithromycin"),   # [SB1] update if Treatmentcode values differ
      labels = c("Placebo", "AZM")
    )
  )

# [SB1] Determine family stacking order:
# [SB1] "Other" always at BOTTOM; remaining families sorted so the
# [SB1] MOST ABUNDANT family sits at the TOP of the stack.
# [SB1] ggplot2 fills upward from position 1 → highest rank = top of bar.
family_rank <- bar_df %>%
  filter(Family != "Other") %>%
  group_by(Family) %>%
  summarise(Total = sum(MeanAbund), .groups = "drop") %>%
  arrange(desc(Total)) %>%        # [SB1] descending: most abundant first
  pull(Family)

# [SB1] Level order: Other (bottom) → least abundant → most abundant (top)
family_levels <- c("Other", rev(family_rank))

bar_df <- bar_df %>%
  mutate(Family = factor(Family, levels = family_levels))

# ============================================================
# [SB1] STEP 6 — Nature-style color palette
# ============================================================
# [SB1] Palette inspired by Nature Microbiology / Cell Host & Microbe:
# [SB1] muted jewel tones, earthy naturals, clean contrast, no neon.

nature_palette <- c(
  "Other"                 = "#C8C8C8",  # [SB1] neutral grey for catch-all
  "Bifidobacteriaceae"    = "#5B4A8A",  # [SB1] deep violet
  "Lachnospiraceae"       = "#C8663A",  # [SB1] terracotta
  "Ruminococcaceae"       = "#E8A44A",  # [SB1] warm amber
  "Bacteroidaceae"        = "#4A9A6F",  # [SB1] forest green
  "Prevotellaceae"        = "#3A7AB5",  # [SB1] steel blue
  "Oscillospiraceae"      = "#78B8A0",  # [SB1] sage teal
  "Streptococcaceae"      = "#C94040",  # [SB1] classic red
  "Enterobacteriaceae"    = "#7BA7D4",  # [SB1] sky blue
  "Eubacteriaceae"        = "#8C6B3E",  # [SB1] bark brown
  "Coriobacteriaceae"     = "#C4A882",  # [SB1] warm sand
  "Veillonellaceae"       = "#D4888A",  # [SB1] dusty rose
  "Clostridiaceae"        = "#6B8E6B",  # [SB1] muted olive
  "Erysipelotrichaceae"   = "#A8C4D8",  # [SB1] pale blue
  "Lactobacillaceae"      = "#E8C87A",  # [SB1] gold
  "Akkermansiaceae"       = "#9B6B9B",  # [SB1] muted purple
  "Actinomycetaceae"      = "#6B9B8E",  # [SB1] blue-green
  "Peptostreptococcaceae" = "#D4A86A",  # [SB1] caramel
  "Flavobacteriaceae"     = "#8B9B6B",  # [SB1] khaki green
  "Peptoniphilaceae"      = "#C4826A",  # [SB1] burnt sienna
  "Porphyromonadaceae"    = "#7BA8B8",  # [SB1] slate
  "Corynebacteriaceae"    = "#B8A8C8",  # [SB1] lavender grey
  "Bacillaceae"           = "#A8B878"   # [SB1] yellow-green
)

# [SB1] Retain only colors for families present in this dataset
families_present <- levels(bar_df$Family)
palette_use      <- nature_palette[names(nature_palette) %in% families_present]

# [SB1] Auto-assign neutral colors to any unmapped family
unmapped <- setdiff(families_present, names(palette_use))
if (length(unmapped) > 0) {
  extra_cols        <- grDevices::colorRampPalette(
    c("#B0C4DE", "#DEB887", "#8FBC8F")
  )(length(unmapped))
  names(extra_cols) <- unmapped
  palette_use       <- c(palette_use, extra_cols)
}

# ============================================================
# [SB1] STEP 7 — Build the Nature-style ggplot
# ============================================================

p_bar <- ggplot(
  bar_df,
  aes(x = Timepoint, y = MeanAbund, fill = Family)
) +

  # [SB1] Stacked bars — thin white separator between segments
  geom_col(
    width     = 0.62,
    color     = "white",
    linewidth = 0.20
  ) +

  # [SB1] Facet: one row per Treatment; strip label on the right
  facet_wrap(
    ~ Treatment,
    ncol           = 1,
    scales         = "fixed",
    strip.position = "right"
  ) +

  # [SB1] Y-axis: 0–100 % with clean percent labels
  scale_y_continuous(
    limits = c(0, 1.002),
    breaks = seq(0, 1, 0.25),
    labels = scales::percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))
  ) +

  # [SB1] Apply Nature palette
  scale_fill_manual(
    values = palette_use,
    name   = "Family",
    # [SB1] Legend order: most abundant at top, Other at bottom
    breaks = rev(family_levels)
  ) +

  # [SB1] Axis labels and title
  labs(
    x     = NULL,
    y     = "Relative Abundance",
    title = "Relative Abundance at Family Level — Age: 1–4 years"
  ) +

  # [SB1] Nature-journal base theme
  theme_classic(base_size = 12) +
  theme(
    # [SB1] Font: Helvetica-style (Nature standard)
    text               = element_text(family = "sans"),

    # [SB1] Plot title
    plot.title         = element_text(
      size   = 13, face = "bold",
      hjust  = 0.5,
      margin = margin(b = 8)
    ),

    # [SB1] Strip labels (Placebo / AZM) — bold, right side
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

    # [SB1] Panel border — dark thin line (Nature style)
    panel.border       = element_rect(
      color     = "#333333",
      fill      = NA,
      linewidth = 0.8
    ),
    panel.background   = element_rect(fill = "white"),
    plot.background    = element_rect(fill = "white", color = NA),

    # [SB1] Axes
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

    # [SB1] Space between the two treatment panels
    panel.spacing      = unit(1.0, "cm"),

    # [SB1] Legend — right side, italic family names
    legend.position    = "right",
    legend.title       = element_text(face = "bold", size = 10),
    legend.text        = element_text(size = 9, face = "italic"),
    legend.key.size    = unit(4.5, "mm"),
    legend.key         = element_rect(color = "white", linewidth = 0.3),
    legend.spacing.y   = unit(1, "mm"),
    legend.margin      = margin(l = 6),

    # [SB1] Outer margins
    plot.margin        = margin(12, 10, 10, 10)
  ) +

  # [SB1] Legend guide: most abundant at top
  guides(
    fill = guide_legend(
      ncol          = 1,
      reverse       = FALSE,
      override.aes  = list(color = "white", linewidth = 0.2)
    )
  )

# [SB1] Preview in RStudio viewer
print(p_bar)

# ============================================================
# [SB1] STEP 8 — Recolor strip backgrounds via gtable
# ============================================================

# [SB1] Convert to gtable for strip surgery
g <- ggplotGrob(p_bar)

# [SB1] Find strip grob indices
strip_idx <- grep("^strip", g$layout$name)

# [SB1] Placebo = warm grey (#E8E8E8), AZM = muted teal (#2E7D6A)
strip_fills <- c("#E8E8E8", "#2E7D6A")
strip_txt   <- c("#1A1A1A", "#FFFFFF")

for (i in seq_along(strip_idx)) {
  j          <- strip_idx[i]
  strip_grob <- g$grobs[[j]]

  # [SB1] Recolor rectangle background
  rect_idx <- which(sapply(
    strip_grob$children,
    function(x) inherits(x, "rect") || inherits(x, "roundrect")
  ))
  if (length(rect_idx) > 0) {
    strip_grob$children[[rect_idx[1]]]$gp$fill <- strip_fills[i]
  }

  # [SB1] Recolor text to contrast against strip background
  txt_idx <- which(sapply(
    strip_grob$children,
    function(x) inherits(x, "titleGrob") || inherits(x, "text")
  ))
  if (length(txt_idx) > 0) {
    strip_grob$children[[txt_idx[1]]]$children[[1]]$gp$col <- strip_txt[i]
  }

  g$grobs[[j]] <- strip_grob
}

# ============================================================
# [SB1] STEP 9 — Save outputs
# ============================================================

out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/Previous_Ana/2.Differ-Age/"

# [SB1] Draw to screen
grid.newpage()
grid.draw(g)

# [SB1] High-resolution PNG (Nature submission quality: 300 dpi)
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

# [SB1] Vector PDF for final manuscript submission
cairo_pdf(
  filename = paste0(out_dir, "RelAbund_StackedBar_Nature_1to4years.pdf"),
  width    = 12.5,
  height   = 11.0
)
grid.newpage()
grid.draw(g)
dev.off()

cat("✓ Saved to:", out_dir, "\n")

# ============================================================
# [SB1] END OF PIPELINE — Stacked Bar: Age Group 1–4 years
# ============================================================
