# ── Beta diversity (Bray-Curtis PCoA): all samples ────────────────────────────

# ── Working directory ─────────────────────────────────────────────────────────

setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/3.0.Beta_Diversity_Overall")
getwd()

# ── Libraries ─────────────────────────────────────────────────────────────────

library(dplyr)
library(ggplot2)
library(scales)
library(grid)
library(stringr)
library(tibble)
library(phyloseq)
list.files()
rm(list = ls());gc()
Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv", check.names = F)
dim(Merged_Meta)

library(vegan)
library(tibble)
library(dplyr)
library(dplyr)
library(stringr)
library(tibble)
library(stringr)
library(phyloseq)

# ── Load the data ─────────────────────────────────────────────────────────────

Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv", check.names = F)
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")
Physeq_Species_TC <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species_transform_sample_counts.rds")
Physeq_Species_LF <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species_LF.rds")

# ── Placebo vs Azithromycin at each timepoint ─────────────────────────────────

library(phyloseq)
library(vegan)
library(ggplot2)
library(dplyr)

sample_data(Physeq_Species_TC)$Treatmentcode <- factor(sample_data(Physeq_Species_TC)$Treatmentcode,
                                                       levels = c("Placebo", "Azithromycin"))

physeq_D01 <- subset_samples(Physeq_Species_TC, TP == "D-01")
physeq_D01 <- prune_taxa(taxa_sums(physeq_D01) > 0, physeq_D01)

dist_D01 <- distance(physeq_D01, method = "bray")
ord_D01  <- ordinate(physeq_D01, method = "PCoA", distance = dist_D01)

eig_D01    <- ord_D01$values$Relative_eig * 100
ord_df_D01 <- plot_ordination(physeq_D01, ord_D01, justDF = TRUE)

meta_D01 <- data.frame(sample_data(physeq_D01))
set.seed(123)

perm_D01 <- adonis2(
  dist_D01 ~ Treatmentcode,
  data = meta_D01,
  permutations = 999)

label_D01 <- paste0(
  "R² = ", round(perm_D01$R2[1], 4), "\n",
  "p = ", round(perm_D01$`Pr(>F)`[1], 3)
)

physeq_D04 <- subset_samples(Physeq_Species_TC, TP == "D-04")
physeq_D04 <- prune_taxa(taxa_sums(physeq_D04) > 0, physeq_D04)

dist_D04 <- distance(physeq_D04, method = "bray")
ord_D04  <- ordinate(physeq_D04, method = "PCoA", distance = dist_D04)

eig_D04    <- ord_D04$values$Relative_eig * 100
ord_df_D04 <- plot_ordination(physeq_D04, ord_D04, justDF = TRUE)

meta_D04 <- data.frame(sample_data(physeq_D04))
set.seed(123)

perm_D04 <- adonis2(
  dist_D04 ~ Treatmentcode,
  data = meta_D04,
  permutations = 999
)

label_D04 <- paste0(
  "R² = ", round(perm_D04$R2[1], 4), "\n",
  "p = ", round(perm_D04$`Pr(>F)`[1], 3)
)

physeq_D180 <- subset_samples(Physeq_Species_TC, TP == "D-180")
physeq_D180 <- prune_taxa(taxa_sums(physeq_D180) > 0, physeq_D180)

dist_D180 <- distance(physeq_D180, method = "bray")
ord_D180  <- ordinate(physeq_D180, method = "PCoA", distance = dist_D180)

eig_D180    <- ord_D180$values$Relative_eig * 100
ord_df_D180 <- plot_ordination(physeq_D180, ord_D180, justDF = TRUE)

meta_D180 <- data.frame(sample_data(physeq_D180))
set.seed(123)

perm_D180 <- adonis2(
  dist_D180 ~ Treatmentcode,
  data = meta_D180,
  permutations = 999
)

label_D180 <- paste0(
  "R² = ", round(perm_D180$R2[1], 4), "\n",
  "p = ", round(perm_D180$`Pr(>F)`[1], 3)
)

# Plots
tp_colors <- c(
  "Placebo" = "#5BB8C1",
  "Azithromycin" = "#E8847A"
)

plot_D01 <- ggplot(
  ord_df_D01,
  aes(Axis.1, Axis.2, color = Treatmentcode, fill = Treatmentcode)
) +
  stat_ellipse(geom = "path", linetype = "dashed") +
  geom_point(shape = 21, size = 2.8, alpha = 0.9) +
  annotate(
    "text",
    x = Inf, y = Inf,
    label = label_D01,
    hjust = 1.05,
    vjust = 1.3,
    fontface = "italic",
    size = 3.8
  ) +
  scale_color_manual(name = NULL, values = tp_colors) +
  scale_fill_manual(name = NULL, values = tp_colors) +
  coord_fixed() +
  labs(
    caption  = "D-01",
    x = paste0("PCoA1 (", round(eig_D01[1], 1), "%)"),
    y = paste0("PCoA2 (", round(eig_D01[2], 1), "%)"),
    color = "Treatment",
    fill = "Treatment"
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    plot.caption    = element_text(hjust = 0.5, face = "bold", size = 13,
                                   margin = margin(t = 8)))

plot_D01

plot_D04 <- ggplot(
  ord_df_D04,
  aes(Axis.1, Axis.2, color = Treatmentcode, fill = Treatmentcode)
) +
  stat_ellipse(geom = "path", linetype = "dashed") +
  geom_point(shape = 21, size = 2.8, alpha = 0.9) +
  annotate(
    "text",
    x = Inf, y = Inf,
    label = label_D04,
    hjust = 1.05,
    vjust = 1.3,
    fontface = "italic",
    size = 3.8
  ) +
  scale_color_manual(name = NULL, values = tp_colors) +
  scale_fill_manual(name = NULL, values = tp_colors) +
  coord_fixed() +
  labs(
    caption = "D-04",
    x = paste0("PCoA1 (", round(eig_D04[1], 1), "%)"),
    y = paste0("PCoA2 (", round(eig_D04[2], 1), "%)"),
    color = "Treatment",
    fill = "Treatment"
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    plot.caption    = element_text(hjust = 0.5, face = "bold", size = 13,
                                   margin = margin(t = 8))
  )

plot_D04

plot_D180 <- ggplot(
  ord_df_D180,
  aes(Axis.1, Axis.2, color = Treatmentcode, fill = Treatmentcode)
) +
  stat_ellipse(geom = "path", linetype = "dashed") +
  geom_point(shape = 21, size = 2.8, alpha = 0.9) +
  annotate(
    "text",
    x = Inf, y = Inf,
    label = label_D180,
    hjust = 1.05,
    vjust = 1.3,
    fontface = "italic",
    size = 3.8
  ) +
  scale_color_manual(name = NULL, values = tp_colors) +
  scale_fill_manual(name = NULL, values = tp_colors) +
  coord_fixed() +
  labs(
    caption = "D-180",
    x = paste0("PCoA1 (", round(eig_D180[1], 1), "%)"),
    y = paste0("PCoA2 (", round(eig_D180[2], 1), "%)"),
    color = "Treatment",
    fill = "Treatment"
  ) +
  theme_bw() +
  theme(
    legend.position = "none",
    plot.caption    = element_text(hjust = 0.5, face = "bold", size = 13,
                                   margin = margin(t = 8))
  )

plot_D180

# Combine and save
library(patchwork)

combined_plot <- (plot_D01 | plot_D04 | plot_D180) +
  plot_layout(guides = "collect") &
  theme(
    legend.position = "top",
    legend.direction = "horizontal",
    legend.title = element_text(face = "bold", size = 12),
    legend.text = element_text(size = 12),
    legend.key = element_rect(fill = "white", color = NA)
  )

combined_plot

ggsave(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/3.0.Beta_Diversity_Overall/beta_bray_combined.png",
  plot = combined_plot,
  width = 11,
  height = 5.5,
  dpi = 600,
  bg = "white")

# ── Timepoint x treatment, all samples together ───────────────────────────────

# Step 1: Bray-Curtis distance
bray_dist <- distance(Physeq_Species_TC, method = "bray")

# Step 2: PCoA ordination
ord_bray <- ordinate(Physeq_Species_TC, method = "PCoA", distance = bray_dist)

# Step 3: Eigenvalues (% of variation explained)
eig_vals <- ord_bray$values$Relative_eig * 100

# Step 4: Plot data
ord_df  <- plot_ordination(Physeq_Species_TC, ord_bray, justDF = TRUE)
meta_df <- data.frame(sample_data(Physeq_Species_TC))

ord_df$TP            <- factor(ord_df$TP, levels = c("D-01", "D-04", "D-180"))
ord_df$Treatmentcode <- factor(ord_df$Treatmentcode, levels = c("Placebo", "Azithromycin"))

# Step 5: Two-way PERMANOVA (TP + treatment + interaction)
set.seed(123)

# The same subjects are sampled at D-01, D-04 and D-180, so samples are not
# independent across timepoints. Shuffling them freely would be pseudoreplication,
# so permutations are restricted within household (strata = CAZ_HH).

# Should return TRUE for every household: one unique treatment per household
check <- meta_df %>%
  group_by(CAZ_HH) %>%
  summarise(n_treatments = n_distinct(Treatmentcode))

table(check$n_treatments)  # should show all households have n_treatments == 1

table(meta_df$Type, meta_df$Treatmentcode)  # balance check

table(meta_df$Type, meta_df$Treatmentcode)
table(meta_df$Type, meta_df$Age_Group)

set.seed(123)

# Terms: row 1 = TP, row 2 = Treatmentcode, row 3 = TP:Treatmentcode.
# Also considered: household type (Type) as an extra term, and betadisper()
# dispersion checks on TP, Treatmentcode and Type.
permanova_res <- adonis2(bray_dist ~ TP * Treatmentcode, data = meta_df, permutations = 999, by = "terms", strata = meta_df$CAZ_HH)
print(permanova_res)
format_p <- function(p) { if (is.na(p)) return("NA"); if (round(p, 3) == 0) "< 0.001" else as.character(round(p, 3)) }

# Label for the interaction term only
label_stats <- paste0("TP × Treatment:  R² = ", round(permanova_res$R2[3], 4),
                      ", p = ", format_p(permanova_res$`Pr(>F)`[3]))
label_stats

# ── Plot: color = timepoint, shape = treatment ────────────────────────────────

tp_colors <- c("D-01"  = "#5BB8C1",
               "D-04"  = "#7CCD7C",
               "D-180" = "#EE6AA7")

tp_fills  <- c("D-01"  = "#5BB8C1",
               "D-04"  = "#7CCD7C",
               "D-180" = "#EE6AA7")

treat_shapes <- c("Placebo"      = 21,
                  "Azithromycin" = 24)

beta_plot <- ggplot(ord_df, aes(x     = Axis.1,
                                y     = Axis.2,
                                color = TP,
                                fill  = TP,
                                shape = Treatmentcode)) +

  # Ellipse border only — no shadow, no fill
  stat_ellipse(aes(group = TP, color = TP),
               geom      = "path",
               linewidth = 0.9,
               linetype  = "solid",
               level     = 0.95) +

  # White halo under points
  geom_point(size   = 3.8,
             shape  = 21,
             color  = "white",
             fill   = "white",
             alpha  = 0.4,
             stroke = 0) +

  geom_point(size   = 2.8,
             alpha  = 0.88,
             stroke = 0.75) +

  # PERMANOVA stats — top right
  annotate("text",
           x        = Inf, y = Inf,
           label    = label_stats,
           hjust    = 1.08, vjust = 1.2,
           size     = 3.6,
           fontface = "italic",
           family   = "mono",
           color    = "grey10") +

  labs(title = "Beta Diversity \u2014 Bray-Curtis Distance",
       x     = paste0("PCoA1 (", round(eig_vals[1], 1), "%)"),
       y     = paste0("PCoA2 (", round(eig_vals[2], 1), "%)"),
       color = "Time Point",
       fill  = "Time Point",
       shape = "Treatment") +

  scale_color_manual(values = tp_colors) +
  scale_fill_manual(values  = tp_fills)  +
  scale_shape_manual(values = treat_shapes) +

  guides(
    color = guide_legend(
      override.aes   = list(size   = 4.5,
                            shape  = 21,
                            stroke = 0.7,
                            fill   = unname(tp_fills)),
      order          = 1,
      title.position = "top"),
    fill  = "none",
    shape = guide_legend(
      override.aes   = list(size   = 4.5,
                            fill   = "grey55",
                            color  = "grey20",
                            stroke = 0.8),
      order          = 2,
      title.position = "top")
  ) +

  coord_fixed() +

  theme_classic(base_size = 13) + theme(
    plot.title       = element_text(hjust  = 0.5,
                                    face   = "bold",
                                    size   = 14,
                                    color  = "grey10",
                                    margin = margin(b = 10)),

    axis.title       = element_text(face  = "bold",
                                    size  = 12,
                                    color = "grey10"),
    axis.text        = element_text(size  = 10.5,
                                    color = "grey20"),
    axis.line        = element_line(color     = "grey30",
                                    linewidth = 0.5),
    axis.ticks       = element_line(color     = "grey50",
                                    linewidth = 0.4),

    panel.background = element_rect(fill  = "#FAFAFA",
                                    color = NA),
    panel.border     = element_rect(color     = "grey25",
                                    fill      = NA,
                                    linewidth = 0.8),
    panel.grid.major = element_line(color     = "grey90",
                                    linewidth = 0.35),
    panel.grid.minor = element_blank(),

    legend.position       = "right",
    legend.title          = element_text(face  = "bold",
                                         size  = 11,
                                         color = "grey10"),
    legend.text           = element_text(size  = 10,
                                         color = "grey20"),
    legend.key            = element_rect(fill  = "white",
                                         color = NA),
    legend.key.height     = unit(0.65, "cm"),
    legend.key.width      = unit(0.65, "cm"),
    legend.spacing.y      = unit(0.45, "cm"),
    legend.box.background = element_blank(),
    legend.background     = element_blank(),
    legend.box.margin     = margin(0, 0, 0, 0),
    legend.margin         = margin(4, 4, 4, 4),

    aspect.ratio    = 1,
    plot.margin     = margin(12, 18, 12, 12),
    plot.background = element_rect(fill  = "white",
                                   color = NA))

beta_plot

ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/3.0.Beta_Diversity_Overall/beta_bray_TP_Treatment.png",
       plot   = beta_plot, width  = 8, height = 7, dpi    = 600, bg     = "white")
