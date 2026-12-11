#------------------- Set Directory------------------------------------------------
setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/4.BetaDiversity_Metadata")
getwd()
#-----------------load packages----------------------------------------------------
library(dplyr)
library(ggplot2)
library(scales)
library(grid)
library(stringr)
library(tibble)
library(stringr)
library(stringr)
library(phyloseq)
library(vegan)
library(patchwork)
rm(list = ls()); gc()
set.seed(123)
#-----------------------------------------------------------------------------
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")
# ============================================================================
# ── Load phyloseq ────────────────────────────────────────────────
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")
# ── Output directory ─────────────────────────────────────────────
out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/4.BetaDiversity_Metadata/"
# ── Gender colours ───────────────────────────────────────────────
gender_colors <- c("Female" = "#E8847A", "Male" = "#5BB8C1")

# ── Shared theme ─────────────────────────────────────────────────
# ── Shared theme ──────────────────────────────────────────────────
pcoa_theme <- theme_bw(base_size = 12) + theme(
    # Format the caption to look like a centered, bold title at the bottom
    plot.caption     = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(t = 10)),
    axis.title       = element_text(face  = "bold", size = 11),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    legend.position  = "none")


legend_theme <- theme(
  legend.position  = "top",
  legend.direction = "horizontal",
  legend.title     = element_text(face = "bold", size = 12),
  legend.text      = element_text(size = 11),
  legend.key       = element_rect(fill = "white", color = NA))

# ================================================================
# STEP 1: Subset Unique — no age group filter
# ================================================================
ps_unique <- subset_samples(Physeq_Species, Type == "Unique")
ps_unique <- transform_sample_counts(ps_unique, function(x) x / sum(x))
ps_unique <- prune_samples(sample_sums(ps_unique) > 0, ps_unique)
ps_unique <- prune_taxa(taxa_sums(ps_unique)   > 0, ps_unique)
# Recode Gender factor
sample_data(ps_unique)$Gender <- factor(sample_data(ps_unique)$Gender,levels = c("Female", "Male"))
sample_data(ps_unique)$TP <- factor(sample_data(ps_unique)$TP,levels = c("D-01", "D-04", "D-180"))
print(table(sample_data(ps_unique)$TP,sample_data(ps_unique)$Gender))
# ================================================================
# SECTION A — D-01
# ================================================================
tp_val            <- "D-01"
ps_D01            <- subset_samples(ps_unique, TP == tp_val)
ps_D01            <- prune_taxa(taxa_sums(ps_D01) > 0, ps_D01)
dist_D01          <- distance(ps_D01, method = "bray")
ord_D01           <- ordinate(ps_D01, method = "PCoA", distance = dist_D01)
eig_D01           <- ord_D01$values$Relative_eig * 100
df_D01            <- plot_ordination(ps_D01, ord_D01, justDF = TRUE)
meta_D01          <- data.frame(sample_data(ps_D01))
df_D01$Gender     <- factor(df_D01$Gender, levels = c("Female", "Male"))
perm_D01          <- adonis2(dist_D01 ~ Gender,data = meta_D01, permutations = 999)
lbl_D01           <- paste0("R\u00b2 = ", round(perm_D01$R2[1], 4),"\np = ",    round(perm_D01$`Pr(>F)`[1], 3))

p_D01 <- ggplot(df_D01,aes(Axis.1, Axis.2, color = Gender, fill = Gender)) +
                stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
                geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
                annotate("text", x = Inf, y = Inf, label = lbl_D01,
                hjust = 1.05, vjust = 1.3, fontface = "italic",
                size = 3.8, color = "grey10") +
                scale_color_manual(values = gender_colors) +
                scale_fill_manual(values  = gender_colors) +
                coord_fixed() +
                labs(caption  = "D-01",
                x = paste0("PCoA1 (", round(eig_D01[1], 1), "%)"),
                y = paste0("PCoA2 (", round(eig_D01[2], 1), "%)"),
                color = "Gender", fill = "Gender") +
                pcoa_theme

# ================================================================
# SECTION B — D-04
# ================================================================
tp_val            <- "D-04"
ps_D04            <- subset_samples(ps_unique, TP == tp_val)
ps_D04            <- prune_taxa(taxa_sums(ps_D04) > 0, ps_D04)
dist_D04          <- distance(ps_D04, method = "bray")
ord_D04           <- ordinate(ps_D04, method = "PCoA", distance = dist_D04)
eig_D04           <- ord_D04$values$Relative_eig * 100
df_D04            <- plot_ordination(ps_D04, ord_D04, justDF = TRUE)
meta_D04          <- data.frame(sample_data(ps_D04))
df_D04$Gender     <- factor(df_D04$Gender, levels = c("Female", "Male"))
perm_D04          <- adonis2(dist_D04 ~ Gender,data = meta_D04, permutations = 999)
lbl_D04           <- paste0("R\u00b2 = ", round(perm_D04$R2[1], 4),"\np = ",    round(perm_D04$`Pr(>F)`[1], 3))

p_D04 <- ggplot(df_D04,aes(Axis.1, Axis.2, color = Gender, fill = Gender)) +
                stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
                geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
                annotate("text", x = Inf, y = Inf, label = lbl_D04,
                hjust = 1.05, vjust = 1.3, fontface = "italic",
                size = 3.8, color = "grey10") +
                scale_color_manual(values = gender_colors) +
                scale_fill_manual(values  = gender_colors) +
                coord_fixed() +
                labs(caption = "D-04",x = paste0("PCoA1 (", round(eig_D04[1], 1), "%)"),
                y = paste0("PCoA2 (", round(eig_D04[2], 1), "%)"),
                color = "Gender", fill = "Gender") + pcoa_theme

# ================================================================
# SECTION C — D-180
# ================================================================
tp_val            <- "D-180"
ps_D180           <- subset_samples(ps_unique, TP == tp_val)
ps_D180           <- prune_taxa(taxa_sums(ps_D180) > 0, ps_D180)
dist_D180         <- distance(ps_D180, method = "bray")
ord_D180          <- ordinate(ps_D180, method = "PCoA", distance = dist_D180)
eig_D180          <- ord_D180$values$Relative_eig * 100
df_D180           <- plot_ordination(ps_D180, ord_D180, justDF = TRUE)
meta_D180         <- data.frame(sample_data(ps_D180))
df_D180$Gender    <- factor(df_D180$Gender, levels = c("Female", "Male"))
perm_D180         <- adonis2(dist_D180 ~ Gender,data = meta_D180, permutations = 999)
lbl_D180          <- paste0("R\u00b2 = ", round(perm_D180$R2[1], 4),"\np = ",    round(perm_D180$`Pr(>F)`[1], 3))

p_D180 <- ggplot(df_D180,aes(Axis.1, Axis.2, color = Gender, fill = Gender)) +
                 stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
                 geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
                 annotate("text", x = Inf, y = Inf, label = lbl_D180,
                 hjust = 1.05, vjust = 1.3, fontface = "italic",
                 size = 3.8, color = "grey10") +
                 scale_color_manual(values = gender_colors) +
                 scale_fill_manual(values  = gender_colors) +
                 coord_fixed() +
                 labs(caption  = "D-180",
                 x = paste0("PCoA1 (", round(eig_D180[1], 1), "%)"),
                 y = paste0("PCoA2 (", round(eig_D180[2], 1), "%)"),
                 color = "Gender", fill = "Gender") +
                 pcoa_theme

# ================================================================
# COMBINE + SAVE
# ================================================================
fig_gender <- (p_D01 | p_D04 | p_D180) +plot_layout(guides = "collect") +
               plot_annotation(
               #title = "Beta Diversity (Bray-Curtis) \u2014 Gender Effect (Unique Samples)",
               theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 15))) &
               legend_theme

fig_gender

ggsave(file.path(out_dir, "gender_beta_unique.png"),plot   = fig_gender,
  width  = 13,height = 5.5,dpi    = 600,bg     = "white")



#here#----------------

#---------------------------------------------------------------------------------------------
#--------------------- Gender-------------------------------------------
# ==========================================================
# Beta Diversity — Gender effect within each Age Group
# Pipeline 1: Unique + 1-4 years
# Pipeline 2: Unique + >=5 years
# ==========================================================

library(phyloseq)
library(vegan)
library(ggplot2)
library(patchwork)

Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")


pcoa_theme <- theme_bw(base_size = 12) + theme(
  # Format the caption to look like a centered, bold title at the bottom
  plot.caption     = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(t = 10)),
  axis.title       = element_text(face  = "bold", size = 11),
  panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
  panel.grid.minor = element_blank(),
  legend.position  = "none")


legend_theme <- theme(
  legend.position  = "top",
  legend.direction = "horizontal",
  legend.title     = element_text(face = "bold", size = 12),
  legend.text      = element_text(size = 11),
  legend.key       = element_rect(fill = "white", color = NA))

# ==========================================================
# 🎨 Shared Gender Colors
# ==========================================================
gender_colors <- c("Female" = "#E8847A","Male"   = "#5BB8C1")
# ==========================================================
# PIPELINE 1 — Unique + 1-4 years
# ==========================================================

gender_ps_14 <- subset_samples(Physeq_Species,Type == "Unique" & Age_Group == "1-4 years")
gender_ps_14 <- transform_sample_counts(gender_ps_14, function(x) x / sum(x))
gender_ps_14 <- prune_samples(sample_sums(gender_ps_14) > 0, gender_ps_14)
gender_ps_14 <- prune_taxa(taxa_sums(gender_ps_14) > 0, gender_ps_14)
sample_data(gender_ps_14)$Gender <- factor(sample_data(gender_ps_14)$Gender,levels = c("Female", "Male"))
sample_data(gender_ps_14)$TP <- factor(sample_data(gender_ps_14)$TP,levels = c("D-01", "D-04", "D-180"))
print(table(sample_data(gender_ps_14)$TP, sample_data(gender_ps_14)$Gender))


# ---------- D-01 ----------
gender_ps_14_D01 <- subset_samples(gender_ps_14, TP == "D-01")
gender_ps_14_D01 <- prune_taxa(taxa_sums(gender_ps_14_D01) > 0, gender_ps_14_D01)
gender_dist_14_D01 <- distance(gender_ps_14_D01, method = "bray")
gender_ord_14_D01  <- ordinate(gender_ps_14_D01, method = "PCoA", distance = gender_dist_14_D01)
gender_eig_14_D01  <- gender_ord_14_D01$values$Relative_eig * 100
gender_df_14_D01   <- plot_ordination(gender_ps_14_D01, gender_ord_14_D01, justDF = TRUE)
gender_meta_14_D01 <- data.frame(sample_data(gender_ps_14_D01))
gender_df_14_D01$Gender <- factor(gender_df_14_D01$Gender,levels = c("Female", "Male"))
gender_perm_14_D01 <- adonis2(gender_dist_14_D01 ~ Gender,data = gender_meta_14_D01,permutations = 999)
gender_label_14_D01 <- paste0("R² = ", round(gender_perm_14_D01$R2[1], 4),"\np = ", round(gender_perm_14_D01$`Pr(>F)`[1], 3))

# ---------- D-04 -----------------------------------------------
gender_ps_14_D04 <- subset_samples(gender_ps_14, TP == "D-04")
gender_ps_14_D04 <- prune_taxa(taxa_sums(gender_ps_14_D04) > 0, gender_ps_14_D04)
gender_dist_14_D04 <- distance(gender_ps_14_D04, method = "bray")
gender_ord_14_D04  <- ordinate(gender_ps_14_D04, method = "PCoA", distance = gender_dist_14_D04)
gender_eig_14_D04  <- gender_ord_14_D04$values$Relative_eig * 100
gender_df_14_D04   <- plot_ordination(gender_ps_14_D04, gender_ord_14_D04, justDF = TRUE)
gender_meta_14_D04 <- data.frame(sample_data(gender_ps_14_D04))
gender_df_14_D04$Gender <- factor(gender_df_14_D04$Gender,levels = c("Female", "Male"))
gender_perm_14_D04 <- adonis2(gender_dist_14_D04 ~ Gender,data = gender_meta_14_D04,permutations = 999)
gender_label_14_D04 <- paste0("R² = ", round(gender_perm_14_D04$R2[1], 4),"\np = ", round(gender_perm_14_D04$`Pr(>F)`[1], 3))


# ---------- D-180 ------------------------------------------------
gender_ps_14_D180 <- subset_samples(gender_ps_14, TP == "D-180")
gender_ps_14_D180 <- prune_taxa(taxa_sums(gender_ps_14_D180) > 0, gender_ps_14_D180)
gender_dist_14_D180 <- distance(gender_ps_14_D180, method = "bray")
gender_ord_14_D180  <- ordinate(gender_ps_14_D180, method = "PCoA", distance = gender_dist_14_D180)
gender_eig_14_D180  <- gender_ord_14_D180$values$Relative_eig * 100
gender_df_14_D180   <- plot_ordination(gender_ps_14_D180, gender_ord_14_D180, justDF = TRUE)
gender_meta_14_D180 <- data.frame(sample_data(gender_ps_14_D180))
gender_df_14_D180$Gender <- factor(gender_df_14_D180$Gender,levels = c("Female", "Male"))
gender_perm_14_D180 <- adonis2(gender_dist_14_D180 ~ Gender,data = gender_meta_14_D180,permutations = 999)
gender_label_14_D180 <- paste0("R² = ", round(gender_perm_14_D180$R2[1], 4),"\np = ", round(gender_perm_14_D180$`Pr(>F)`[1], 3))


# ==========================================================
# Plots — 1-4 years
# ==========================================================

gender_plot_14_D01 <- ggplot(gender_df_14_D01,
                      aes(Axis.1, Axis.2, color = Gender, fill = Gender)) +
                      stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
                      geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
                      annotate("text",
                      x = Inf, y = Inf,
                      label = gender_label_14_D01,
                      hjust = 1.05,
                      vjust = 1.3,
                      fontface = "italic",
                      size = 3.8,
                      color = "grey10") +
                      scale_color_manual(values = gender_colors) +
                      scale_fill_manual(values = gender_colors) +
                      coord_fixed() +
                     labs(
                     caption = "D-01",
                     x = paste0("PCoA1 (", round(eig_D180[1], 1), "%)"),
                     y = paste0("PCoA2 (", round(eig_D180[2], 1), "%)"),
                     color = "Gender", fill = "Gender") +
  pcoa_theme






gender_plot_14_D04 <- ggplot(gender_df_14_D04,
                             aes(Axis.1, Axis.2, color = Gender, 
                                 fill = Gender)) +
                             stat_ellipse(geom = "path", 
                                          linetype = "dashed", 
                                          linewidth = 0.8) +
                             geom_point(shape = 21, size = 2.8, 
                                        alpha = 0.88, stroke = 0.6) +
                             annotate(
                              "text",
                             x = Inf, y = Inf,
                             label = gender_label_14_D04,
                             hjust = 1.05,
                             vjust = 1.3,
                             fontface = "italic",
                             size = 3.8,
                             color = "grey10") +
                             scale_color_manual(values = gender_colors) +
                             scale_fill_manual(values = gender_colors) +
                             coord_fixed() +
                             labs(
                             caption = "D-04",
                             x = paste0("PCoA1 (", round(eig_D180[1], 1), "%)"),
                             y = paste0("PCoA2 (", round(eig_D180[2], 1), "%)"),
                             color = "Gender", fill = "Gender") +
  pcoa_theme


gender_plot_14_D180 <- ggplot(gender_df_14_D180,
                       aes(Axis.1, Axis.2, color = Gender, fill = Gender)) +
                       stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
                       geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
                       annotate("text",
                       x = Inf, y = Inf,
                       label = gender_label_14_D180,
                       hjust = 1.05,
                       vjust = 1.3,
                       fontface = "italic",
                       size = 3.8,
                       color = "grey10") +
                       scale_color_manual(values = gender_colors) +
                       scale_fill_manual(values = gender_colors) +
                       coord_fixed() +
                       labs(caption = "D-180",
                            x = paste0("PCoA1 (", round(eig_D180[1], 1), "%)"),
                            y = paste0("PCoA2 (", round(eig_D180[2], 1), "%)"),
                            color = "Gender", fill = "Gender") +
  pcoa_theme


# ---------- Combine — 1-4 years ----------
gender_fig_14 <- (gender_plot_14_D01 | gender_plot_14_D04 |gender_plot_14_D180) +
                 plot_layout(guides = "collect") +
  plot_annotation(
    #title = "Gender 1-4 years",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 15))) &
  legend_theme

gender_fig_14

ggsave(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/4.BetaDiversity_Metadata/gender_beta_age1to4.png",
  plot = gender_fig_14,width = 13,height = 5.5,dpi = 600,bg = "white")


# ==========================================================
# PIPELINE 2 — Unique + >=5 years

pcoa_theme <- theme_bw(base_size = 12) + theme(
  # Format the caption to look like a centered, bold title at the bottom
  plot.caption     = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(t = 10)),
  axis.title       = element_text(face  = "bold", size = 11),
  panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
  panel.grid.minor = element_blank(),
  legend.position  = "none")


legend_theme <- theme(
  legend.position  = "top",
  legend.direction = "horizontal",
  legend.title     = element_text(face = "bold", size = 12),
  legend.text      = element_text(size = 11),
  legend.key       = element_rect(fill = "white", color = NA))

# ==========================================================

gender_ps_5p <- subset_samples(Physeq_Species,Type == "Unique" & Age_Group == ">=5 years")
gender_ps_5p <- transform_sample_counts(gender_ps_5p, function(x) x / sum(x))
gender_ps_5p <- prune_samples(sample_sums(gender_ps_5p) > 0, gender_ps_5p)
gender_ps_5p <- prune_taxa(taxa_sums(gender_ps_5p) > 0, gender_ps_5p)
sample_data(gender_ps_5p)$Gender <- factor(sample_data(gender_ps_5p)$Gender,levels = c("Female", "Male"))
sample_data(gender_ps_5p)$TP <- factor(sample_data(gender_ps_5p)$TP,levels = c("D-01", "D-04", "D-180"))
print(table(sample_data(gender_ps_5p)$TP, sample_data(gender_ps_5p)$Gender))
# ---------- D-01 ----------
gender_ps_5p_D01 <- subset_samples(gender_ps_5p, TP == "D-01")
gender_ps_5p_D01 <- prune_taxa(taxa_sums(gender_ps_5p_D01) > 0, gender_ps_5p_D01)
gender_dist_5p_D01 <- distance(gender_ps_5p_D01, method = "bray")
gender_ord_5p_D01  <- ordinate(gender_ps_5p_D01, method = "PCoA", distance = gender_dist_5p_D01)
gender_eig_5p_D01  <- gender_ord_5p_D01$values$Relative_eig * 100
gender_df_5p_D01   <- plot_ordination(gender_ps_5p_D01, gender_ord_5p_D01, justDF = TRUE)
gender_meta_5p_D01 <- data.frame(sample_data(gender_ps_5p_D01))
gender_df_5p_D01$Gender <- factor(gender_df_5p_D01$Gender,levels = c("Female", "Male"))
gender_perm_5p_D01 <- adonis2(gender_dist_5p_D01 ~ Gender,data = gender_meta_5p_D01,permutations = 999)
gender_label_5p_D01 <- paste0("R² = ", round(gender_perm_5p_D01$R2[1], 4),"\np = ", round(gender_perm_5p_D01$`Pr(>F)`[1], 3))


# ---------- D-04 ----------
gender_ps_5p_D04 <- subset_samples(gender_ps_5p, TP == "D-04")
gender_ps_5p_D04 <- prune_taxa(taxa_sums(gender_ps_5p_D04) > 0, gender_ps_5p_D04)
gender_dist_5p_D04 <- distance(gender_ps_5p_D04, method = "bray")
gender_ord_5p_D04  <- ordinate(gender_ps_5p_D04, method = "PCoA", distance = gender_dist_5p_D04)
gender_eig_5p_D04  <- gender_ord_5p_D04$values$Relative_eig * 100
gender_df_5p_D04   <- plot_ordination(gender_ps_5p_D04, gender_ord_5p_D04, justDF = TRUE)
gender_meta_5p_D04 <- data.frame(sample_data(gender_ps_5p_D04))
gender_df_5p_D04$Gender <- factor(gender_df_5p_D04$Gender,levels = c("Female", "Male"))
gender_perm_5p_D04 <- adonis2(gender_dist_5p_D04 ~ Gender,data = gender_meta_5p_D04,permutations = 999)
gender_label_5p_D04 <- paste0("R² = ", round(gender_perm_5p_D04$R2[1], 4),"\np = ", round(gender_perm_5p_D04$`Pr(>F)`[1], 3))


# ---------- D-180 ----------
gender_ps_5p_D180 <- subset_samples(gender_ps_5p, TP == "D-180")
gender_ps_5p_D180 <- prune_taxa(taxa_sums(gender_ps_5p_D180) > 0, gender_ps_5p_D180)
gender_dist_5p_D180 <- distance(gender_ps_5p_D180, method = "bray")
gender_ord_5p_D180  <- ordinate(gender_ps_5p_D180, method = "PCoA", distance = gender_dist_5p_D180)
gender_eig_5p_D180  <- gender_ord_5p_D180$values$Relative_eig * 100
gender_df_5p_D180   <- plot_ordination(gender_ps_5p_D180, gender_ord_5p_D180, justDF = TRUE)
gender_meta_5p_D180 <- data.frame(sample_data(gender_ps_5p_D180))
gender_df_5p_D180$Gender <- factor(gender_df_5p_D180$Gender,levels = c("Female", "Male"))
gender_perm_5p_D180 <- adonis2(gender_dist_5p_D180 ~ Gender,data = gender_meta_5p_D180,permutations = 999)
gender_label_5p_D180 <- paste0("R² = ", round(gender_perm_5p_D180$R2[1], 4),"\np = ", round(gender_perm_5p_D180$`Pr(>F)`[1], 3))


# ==========================================================
# Plots — >=5 years
# ==========================================================

gender_plot_5p_D01 <- ggplot(gender_df_5p_D01,aes(Axis.1, Axis.2, color = Gender, fill = Gender)) +
                      stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
                      geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
                      annotate(
                      "text",
                       x = Inf, y = Inf,
                      label = gender_label_5p_D01,
                     hjust = 1.05,
                     vjust = 1.3,
                     fontface = "italic",
                     size = 3.8,
                     color = "grey10") +
                     scale_color_manual(values = gender_colors) +
                     scale_fill_manual(values = gender_colors) +
                     coord_fixed() +
                     labs(caption = "D-01",
                          x = paste0("PCoA1 (", round(eig_D180[1], 1), "%)"),
                          y = paste0("PCoA2 (", round(eig_D180[2], 1), "%)"),
                          color = "Gender", fill = "Gender") +
  pcoa_theme


gender_plot_5p_D04 <- ggplot(gender_df_5p_D04,
                      aes(Axis.1, Axis.2, color = Gender, fill = Gender)) +
                      stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
                      geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
                      annotate("text",
                      x = Inf, y = Inf,
                      label = gender_label_5p_D04,
                      hjust = 1.05,
                      vjust = 1.3,
                      fontface = "italic",
                      size = 3.8,
                      color = "grey10") +
                      scale_color_manual(values = gender_colors) +
                      scale_fill_manual(values = gender_colors) +
                      coord_fixed() +
                      labs(
                      caption = "D-04",
                      x = paste0("PCoA1 (", round(eig_D180[1], 1), "%)"),
                      y = paste0("PCoA2 (", round(eig_D180[2], 1), "%)"),
                      color = "Gender", fill = "Gender") +
  pcoa_theme


gender_plot_5p_D180 <- ggplot(gender_df_5p_D180,
                       aes(Axis.1, Axis.2, color = Gender, fill = Gender)) +
                       stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
                       geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
                       annotate("text",
                       x = Inf, y = Inf,
                       label = gender_label_5p_D180,
                       hjust = 1.05,
                       vjust = 1.3,fontface = "italic",
                       size = 3.8,color = "grey10") +
                       scale_color_manual(values = gender_colors) +
                       scale_fill_manual(values = gender_colors) +
                       coord_fixed() +
                       labs(
                       caption = "D-180",
                       x = paste0("PCoA1 (", round(eig_D180[1], 1), "%)"),
                       y = paste0("PCoA2 (", round(eig_D180[2], 1), "%)"),
                       color = "Gender", fill = "Gender") +
  pcoa_theme


# ---------- Combine — >=5 years ----------
gender_fig_5p <- (gender_plot_5p_D01 |gender_plot_5p_D04 | gender_plot_5p_D180) +
                 plot_layout(guides = "collect") +
  plot_annotation(
    #title = "Gender >=5 years",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 15))) &
  legend_theme

gender_fig_5p

ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/4.BetaDiversity_Metadata/gender_beta_age5plus.png",
  plot = gender_fig_5p,width = 13,height = 5.5,dpi = 600,bg = "white")

#-------------------------------------------------------------------------------------------------

#--------------- Total Household Number and beta diversity---------------------
# ================================================================
# Beta Diversity — Household Size (TotMem)
# Full phyloseq — NO subsetting (no Type, no Age_Group filter)
# Split at MEDIAN: High >= median | Low < median
# Three timepoints: D-01 | D-04 | D-180
# ================================================================

library(phyloseq)
library(vegan)
library(ggplot2)
library(patchwork)
rm(list = ls()); gc()
set.seed(123)
# ── Load phyloseq ────────────────────────────────────────────────
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")
# ── Output directory ─────────────────────────────────────────────
out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/4.BetaDiversity_Metadata/"
# ── Relative abundance — full dataset, no subsetting ─────────────
ps_full <- transform_sample_counts(Physeq_Species,function(x) x / sum(x))
ps_full <- prune_samples(sample_sums(ps_full) > 0, ps_full)
ps_full <- prune_taxa(taxa_sums(ps_full)   > 0, ps_full)
# ── Shared theme ──────────────────────────────────────────────────
pcoa_theme <- theme_bw(base_size = 12) +
  theme(
    # Format the caption to look like a centered, bold title at the bottom
    plot.caption     = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(t = 10)),
    axis.title       = element_text(face  = "bold", size = 11),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    legend.position  = "none")


legend_theme <- theme(
  legend.position  = "top",
  legend.direction = "horizontal",
  legend.title     = element_text(face = "bold", size = 12),
  legend.text      = element_text(size = 11),
  legend.key       = element_rect(fill = "white", color = NA))

# ── Colours ───────────────────────────────────────────────────────
totmem_colors <- c(">=5 members" = "#5BB8C1", "<5 members" = "#E8847A")

# ================================================================
# ================================================================
sd_A10 <- data.frame(sample_data(ps_full))
sd_A10$TotMem <- as.numeric(as.character(sd_A10$TotMem))
totmem_median <- median(sd_A10$TotMem, na.rm = TRUE)
sd_A10$HHSize <- ifelse(is.na(sd_A10$TotMem), NA,ifelse(sd_A10$TotMem >= totmem_median, ">=5 members", "<5 members"))
sd_A10$HHSize <- factor(sd_A10$HHSize, levels = c(">=5 members", "<5 members"))
ps_A10 <- ps_full
sample_data(ps_A10) <- sample_data(sd_A10)
print(table(sample_data(ps_A10)$TP, sample_data(ps_A10)$HHSize))

# ================================================================
# SECTION A — D-01
# ================================================================
tp_val <- "D-01"
ps_tp  <- subset_samples(ps_A10, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)
dist_A10_D01      <- distance(ps_tp, method = "bray")
ord_A10_D01       <- ordinate(ps_tp, method = "PCoA",distance = dist_A10_D01)
eig_A10_D01       <- ord_A10_D01$values$Relative_eig * 100
df_A10_D01        <- plot_ordination(ps_tp, ord_A10_D01, justDF = TRUE)
df_A10_D01$HHSize <- factor(df_A10_D01$HHSize, levels = c(">=5 members", "<5 members"))
meta_A10_D01      <- data.frame(sample_data(ps_tp))
perm_A10_D01 <- adonis2(dist_A10_D01 ~ HHSize,data = meta_A10_D01, permutations = 999)
lbl_A10_D01  <- paste0("R\u00b2 = ", round(perm_A10_D01$R2[1], 4),"\np = ",     round(perm_A10_D01$`Pr(>F)`[1], 3))
p_A10_D01 <- ggplot(df_A10_D01,
                    aes(Axis.1, Axis.2,
                        color = HHSize, fill = HHSize)) +
                     stat_ellipse(geom = "path", linetype = "dashed",
                     linewidth = 0.8) +
                     geom_point(shape = 21, size = 2.8, 
                                alpha = 0.88, stroke = 0.6) +
                     annotate("text", x = Inf, y = Inf, label = lbl_A10_D01,
                     hjust = 1.05, vjust = 1.3, fontface = "italic",
                     size = 3.8, color = "grey10") +
                     scale_color_manual(values = totmem_colors) +
                     scale_fill_manual(values  = totmem_colors) +
                     coord_fixed() +
                     labs(caption = "D-01",
                     x = paste0("PCoA1 (", round(eig_A10_D01[1], 1), "%)"),
                     y = paste0("PCoA2 (", round(eig_A10_D01[2], 1), "%)"),
                     color = "Household Size", fill = "Household Size") +
  pcoa_theme

# ================================================================
# SECTION B — D-04
# ================================================================
tp_val <- "D-04"
ps_tp  <- subset_samples(ps_A10, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)
dist_A10_D04      <- distance(ps_tp, method = "bray")
ord_A10_D04       <- ordinate(ps_tp, method = "PCoA",distance = dist_A10_D04)
eig_A10_D04       <- ord_A10_D04$values$Relative_eig * 100
df_A10_D04        <- plot_ordination(ps_tp, ord_A10_D04, justDF = TRUE)
df_A10_D04$HHSize <- factor(df_A10_D04$HHSize, levels = c(">=5 members", "<5 members"))
meta_A10_D04      <- data.frame(sample_data(ps_tp))
perm_A10_D04 <- adonis2(dist_A10_D04 ~ HHSize,data = meta_A10_D04, permutations = 999)
lbl_A10_D04  <- paste0("R\u00b2 = ", round(perm_A10_D04$R2[1], 4),"\np = ",     round(perm_A10_D04$`Pr(>F)`[1], 3))

p_A10_D04 <- ggplot(df_A10_D04,aes(Axis.1, Axis.2,
                        color = HHSize, fill = HHSize)) +
                    stat_ellipse(geom = "path", linetype = "dashed",linewidth = 0.8) +
                    geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
                    annotate("text", x = Inf, y = Inf, label = lbl_A10_D04,
                    hjust = 1.05, vjust = 1.3, fontface = "italic",
                    size = 3.8, color = "grey10") +
                    scale_color_manual(values = totmem_colors) +
                    scale_fill_manual(values  = totmem_colors) +
                    coord_fixed() +
                    labs(caption = "D-04",
                    x = paste0("PCoA1 (", round(eig_A10_D04[1], 1), "%)"),
                    y = paste0("PCoA2 (", round(eig_A10_D04[2], 1), "%)"),
                    color = "Household Size", fill = "Household Size") +
                    pcoa_theme

# ================================================================
# SECTION C — D-180
# ================================================================
tp_val <- "D-180"
ps_tp  <- subset_samples(ps_A10, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)
dist_A10_D180      <- distance(ps_tp, method = "bray")
ord_A10_D180       <- ordinate(ps_tp, method = "PCoA",distance = dist_A10_D180)
eig_A10_D180       <- ord_A10_D180$values$Relative_eig * 100
df_A10_D180        <- plot_ordination(ps_tp, ord_A10_D180, justDF = TRUE)
df_A10_D180$HHSize <- factor(df_A10_D180$HHSize, levels = c(">=5 members", "<5 members"))
meta_A10_D180      <- data.frame(sample_data(ps_tp))
perm_A10_D180 <- adonis2(dist_A10_D180 ~ HHSize,data = meta_A10_D180, permutations = 999)
lbl_A10_D180  <- paste0("R\u00b2 = ", round(perm_A10_D180$R2[1], 4),"\np = ",     round(perm_A10_D180$`Pr(>F)`[1], 3))

p_A10_D180 <- ggplot(df_A10_D180,
                     aes(Axis.1, Axis.2,
                         color = HHSize, fill = HHSize)) +
               stat_ellipse(geom = "path", linetype = "dashed",
               linewidth = 0.8) +
               geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
               annotate("text", x = Inf, y = Inf, label = lbl_A10_D180,
               hjust = 1.05, vjust = 1.3, fontface = "italic",
               size = 3.8, color = "grey10") +
               scale_color_manual(values = totmem_colors) +
               scale_fill_manual(values  = totmem_colors) +
               coord_fixed() +
              labs(caption = "D-180",
              x = paste0("PCoA1 (", round(eig_A10_D180[1], 1), "%)"),
              y = paste0("PCoA2 (", round(eig_A10_D180[2], 1), "%)"),
              color = "Household Size", fill = "Household Size") +
  pcoa_theme

# ================================================================
# COMBINE + SAVE
# ================================================================
fig_A10 <- (p_A10_D01 | p_A10_D04 | p_A10_D180) +plot_layout(guides = "collect") +
           plot_annotation( #title = paste0("Beta Diversity (Bray-Curtis) \u2014 Household Size"," (Median Split: ", totmem_median, " members)"),
           theme = theme(plot.title = element_text(hjust = 0.5,
                                face  = "bold",
                                size  = 15))) & legend_theme

fig_A10
ggsave(file.path(out_dir, "beta_TotMem_HighVsLow.png"),plot = fig_A10,width  = 13,height = 5.5,dpi=600,bg="white")

#------------------------------------------------------------------------------
# ================================================================
# Beta Diversity — Household Size (TotMem) — THREE GROUPS
# Full phyloseq — NO subsetting (no Type, no Age_Group filter)
# Groups:
#   Small  = 1 to 4 members
#   Medium = 5 to 6 members
#   Large  = 7 and above
# Three timepoints: D-01 | D-04 | D-180
# ================================================================
library(phyloseq)
library(vegan)
library(ggplot2)
library(patchwork)
rm(list = ls()); gc()
set.seed(123)

# ── Load phyloseq ─────────────────────────────────────────────────
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")
# ── Output directory ──────────────────────────────────────────────
out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/4.BetaDiversity_Metadata/"
# ── Relative abundance — full dataset, no subsetting ─────────────
ps_full <- transform_sample_counts(Physeq_Species,function(x) x / sum(x))
ps_full <- prune_samples(sample_sums(ps_full) > 0, ps_full)
ps_full <- prune_taxa(taxa_sums(ps_full)   > 0, ps_full)
# ── Shared theme ──────────────────────────────────────────────────
pcoa_theme <- theme_bw(base_size = 12) +theme(
    # Format the caption to look like a centered, bold title at the bottom
    plot.caption     = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(t = 10)),
    axis.title       = element_text(face  = "bold", size = 11),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    legend.position  = "none")

legend_theme <- theme(
  legend.position  = "top",
  legend.direction = "horizontal",
  legend.title     = element_text(face = "bold", size = 12),
  legend.text      = element_text(size = 11),
  legend.key       = element_rect(fill = "white", color = NA))

# ── Three-group colours ───────────────────────────────────────────
hh_colors <- c("<5 members" = "#5BB8C1","5-6 members" = "#43CD80","7-15 members" = "#E8847A")
# ================================================================
# Recode TotMem into three groups
# ================================================================
sd_hh <- data.frame(sample_data(ps_full))
sd_hh$TotMem <- as.numeric(as.character(sd_hh$TotMem))
sd_hh$HHSize3 <- ifelse(is.na(sd_hh$TotMem), NA,
                        ifelse(sd_hh$TotMem <= 4, "<5 members",
                               ifelse(sd_hh$TotMem %in% c(5, 6), "5-6 members", "7-15 members")))
ps_hh <- ps_full
#----------------------------------------------------------------
sample_data(ps_hh) <- sample_data(sd_hh)
print(table(sample_data(ps_hh)$TP,sample_data(ps_hh)$HHSize3))
# ================================================================
# SECTION A — D-01
# ================================================================
tp_val <- "D-01"
ps_tp  <- subset_samples(ps_hh, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)
dist_hh_D01       <- distance(ps_tp, method = "bray")
ord_hh_D01        <- ordinate(ps_tp, method = "PCoA",distance = dist_hh_D01)
eig_hh_D01        <- ord_hh_D01$values$Relative_eig * 100
df_hh_D01         <- plot_ordination(ps_tp, ord_hh_D01, justDF = TRUE)
df_hh_D01$HHSize3 <- factor(df_hh_D01$HHSize3,levels = c("<5 members","5-6 members","7-15 members"))
meta_hh_D01       <- data.frame(sample_data(ps_tp))

perm_hh_D01 <- adonis2(dist_hh_D01 ~ HHSize3,data = meta_hh_D01, permutations = 999)
lbl_hh_D01  <- paste0("R\u00b2 = ", round(perm_hh_D01$R2[1], 4),"\np = ",     round(perm_hh_D01$`Pr(>F)`[1], 3))
p_hh_D01 <- ggplot(df_hh_D01,aes(Axis.1, Axis.2,
                       color = HHSize3, fill = HHSize3)) +
            stat_ellipse(geom = "path", linetype = "dashed",
               linewidth = 0.8) +
            geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
           annotate("text", x = Inf, y = Inf, label = lbl_hh_D01,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
           scale_color_manual(values = hh_colors) +
           scale_fill_manual(values  = hh_colors) +
           coord_fixed() +
  # Change title to caption
          labs(caption = "D-01", 
          x = paste0("PCoA1 (", round(eig_hh_D01[1], 1), "%)"),
          y = paste0("PCoA2 (", round(eig_hh_D01[2], 1), "%)"),
          color = "Household Size", fill = "Household Size") +
  pcoa_theme

# ================================================================
# SECTION B — D-04
# ================================================================
tp_val <- "D-04"
ps_tp  <- subset_samples(ps_hh, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)
dist_hh_D04       <- distance(ps_tp, method = "bray")
ord_hh_D04        <- ordinate(ps_tp, method = "PCoA",distance = dist_hh_D04)
eig_hh_D04        <- ord_hh_D04$values$Relative_eig * 100
df_hh_D04         <- plot_ordination(ps_tp, ord_hh_D04, justDF = TRUE)
df_hh_D04$HHSize3 <- factor(df_hh_D04$HHSize3,levels = c("<5 members","5-6 members","7-15 members"))
meta_hh_D04       <- data.frame(sample_data(ps_tp))

perm_hh_D04 <- adonis2(dist_hh_D04 ~ HHSize3,data = meta_hh_D04, permutations = 999)

lbl_hh_D04  <- paste0("R\u00b2 = ", round(perm_hh_D04$R2[1], 4),"\np = ", round(perm_hh_D04$`Pr(>F)`[1], 3))

p_hh_D04 <- ggplot(df_hh_D04,aes(Axis.1, Axis.2,color = HHSize3, fill = HHSize3)) +
                   stat_ellipse(geom = "path", linetype = "dashed",linewidth = 0.8) +
                   geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
                   annotate("text", x = Inf, y = Inf, label = lbl_hh_D04,hjust = 1.05, vjust = 1.3, fontface = "italic",
                   size = 3.8, color = "grey10") +
                   scale_color_manual(values = hh_colors) +
                   scale_fill_manual(values  = hh_colors) +
                   coord_fixed() +
  # Change title to caption
                  labs(caption = "D-04",
                  x = paste0("PCoA1 (", round(eig_hh_D04[1], 1), "%)"),
                  y = paste0("PCoA2 (", round(eig_hh_D04[2], 1), "%)"),
              color = "Household Size", fill = "Household Size") +
              pcoa_theme

# ================================================================
# SECTION C — D-180
# ================================================================
tp_val <- "D-180"
ps_tp  <- subset_samples(ps_hh, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_hh_D180       <- distance(ps_tp, method = "bray")
ord_hh_D180        <- ordinate(ps_tp, method = "PCoA",distance = dist_hh_D180)
eig_hh_D180        <- ord_hh_D180$values$Relative_eig * 100
df_hh_D180         <- plot_ordination(ps_tp, ord_hh_D180, justDF = TRUE)
df_hh_D180$HHSize3 <- factor(df_hh_D180$HHSize3,levels = c("<5 members","5-6 members","7-15 members"))
meta_hh_D180       <- data.frame(sample_data(ps_tp))
perm_hh_D180 <- adonis2(dist_hh_D180 ~ HHSize3,data = meta_hh_D180, permutations = 999)
lbl_hh_D180  <- paste0("R\u00b2 = ", round(perm_hh_D180$R2[1], 4), "\np = ",  round(perm_hh_D180$`Pr(>F)`[1], 3))
p_hh_D180 <- ggplot(df_hh_D180,aes(Axis.1, Axis.2,
                        color = HHSize3, fill = HHSize3)) +
            stat_ellipse(geom = "path", linetype = "dashed",
               linewidth = 0.8) +
           geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
           annotate("text", x = Inf, y = Inf, label = lbl_hh_D180,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
          scale_color_manual(values = hh_colors) +
          scale_fill_manual(values  = hh_colors) +
          coord_fixed() +
  # Change title to caption
         labs(caption = "D-180",
         x = paste0("PCoA1 (", round(eig_hh_D180[1], 1), "%)"),
        y = paste0("PCoA2 (", round(eig_hh_D180[2], 1), "%)"),
        color = "Household Size", fill = "Household Size") +
       pcoa_theme

# ================================================================
# COMBINE + SAVE
# ================================================================
fig_hh3 <- (p_hh_D01 | p_hh_D04 | p_hh_D180) +plot_layout(guides = "collect") +
  plot_annotation(
    #title = "Beta Diversity (Bray-Curtis) \u2014 Household Size 3\u20134 | 5\u20136 | 7+)",
    theme = theme(
    plot.title = element_text(hjust = 0.5,face  = "bold",size  = 15))) & legend_theme

fig_hh3

ggsave(file.path(out_dir, "beta_HouseholdSize_3Group.png"),plot   = fig_hh3,width  = 13,height = 5.5,dpi    = 600,bg     = "white")

#--------------------------- Sdrinking water------------------------

# ================================================================
rm(list = ls());gc()
library(phyloseq)
library(vegan)
library(ggplot2)
library(patchwork)

# ---- (Run this block only if ps_full is not already in your session) ----
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/4.BetaDiversity_Metadata/"
ps_full <- transform_sample_counts(Physeq_Species, function(x) x / sum(x))
ps_full <- prune_samples(sample_sums(ps_full) > 0, ps_full)
ps_full <- prune_taxa(taxa_sums(ps_full)   > 0, ps_full)
#
# ── Shared theme ──────────────────────────────────────────────────
pcoa_theme <- theme_bw(base_size = 12) +theme(
    # Format the caption to look like a centered, bold title at the bottom
    plot.caption     = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(t = 10)),
    axis.title       = element_text(face  = "bold", size = 11),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    legend.position  = "none")

legend_theme <- theme(legend.position  = "top",
                      legend.direction = "horizontal",
                      legend.title     = element_text(face = "bold", size = 12),
                      legend.text      = element_text(size = 11),
                      legend.key       = element_rect(fill = "white", color = NA))
# ---------------------------------------------------------------------------

# 🎨 Colors for water safety groups
water_colors <- c("Boiled/Tubewell" = "#5BB8C1", "Tap/other sources" = "#E8847A")

# ==========================================================
# ==========================================================
sd_A9 <- data.frame(sample_data(ps_full))
sd_A9$WaterSafety <- ifelse(sd_A9$SdrinWa %in% c(3, 4), "Boiled/Tubewell",ifelse(sd_A9$SdrinWa %in% c(1, 2, 5), "Tap/other sources",NA))
#safe = Boiled/Tubewell 
#unsafe = Tap/other sources
sd_A9$WaterSafety <- factor(sd_A9$WaterSafety, levels = c("Boiled/Tubewell", "Tap/other sources"))
ps_A9 <- ps_full
sample_data(ps_A9) <- sample_data(sd_A9) 
print(table(sample_data(ps_A9)$TP, sample_data(ps_A9)$WaterSafety))
# ==========================================================
# D-01
# ==========================================================
tp_val <- "D-01"
ps_tp  <- subset_samples(ps_A9, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)
dist_A9_D01 <- distance(ps_tp, method = "bray")
ord_A9_D01  <- ordinate(ps_tp, method = "PCoA", distance = dist_A9_D01)
eig_A9_D01  <- ord_A9_D01$values$Relative_eig * 100
df_A9_D01   <- plot_ordination(ps_tp, ord_A9_D01, justDF = TRUE)
df_A9_D01$WaterSafety <- factor(df_A9_D01$WaterSafety, levels = c("Boiled/Tubewell", "Tap/other sources"))
meta_A9_D01 <- data.frame(sample_data(ps_tp))

perm_A9_D01 <- adonis2(dist_A9_D01 ~ WaterSafety, data = meta_A9_D01,permutations = 999)
lbl_A9_D01  <- paste0("R\u00b2 = ", round(perm_A9_D01$R2[1], 4),"\np = ",     round(perm_A9_D01$`Pr(>F)`[1], 3))
p_A9_D01 <- ggplot(df_A9_D01,
                   aes(Axis.1, Axis.2, color = WaterSafety, fill = WaterSafety)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_A9_D01,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = water_colors) +
  scale_fill_manual(values  = water_colors) +
  coord_fixed() +
  labs(caption = "D-01",
       x = paste0("PCoA1 (", round(eig_A9_D01[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_A9_D01[2], 1), "%)"),
       color = "Drinking Water Source", fill = "Drinking Water Source") +
  pcoa_theme
# ==========================================================
# D-04
# ==========================================================
tp_val <- "D-04"
ps_tp  <- subset_samples(ps_A9, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)
dist_A9_D04 <- distance(ps_tp, method = "bray")
ord_A9_D04  <- ordinate(ps_tp, method = "PCoA", distance = dist_A9_D04)
eig_A9_D04  <- ord_A9_D04$values$Relative_eig * 100
df_A9_D04   <- plot_ordination(ps_tp, ord_A9_D04, justDF = TRUE)
df_A9_D04$WaterSafety <- factor(df_A9_D04$WaterSafety, levels = c("Boiled/Tubewell", "Tap/other sources"))
meta_A9_D04 <- data.frame(sample_data(ps_tp))

perm_A9_D04 <- adonis2(dist_A9_D04 ~ WaterSafety, data = meta_A9_D04,permutations = 999)
lbl_A9_D04  <- paste0("R\u00b2 = ", round(perm_A9_D04$R2[1], 4),"\np = ",     round(perm_A9_D04$`Pr(>F)`[1], 3))
p_A9_D04 <- ggplot(df_A9_D04,
                   aes(Axis.1, Axis.2, color = WaterSafety, fill = WaterSafety)) +
            stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
            geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
            annotate("text", x = Inf, y = Inf, label = lbl_A9_D04,
            hjust = 1.05, vjust = 1.3, fontface = "italic",
            size = 3.8, color = "grey10") +
            scale_color_manual(values = water_colors) +
            scale_fill_manual(values  = water_colors) +
            coord_fixed() +
            labs(caption = "D-04",
            x = paste0("PCoA1 (", round(eig_A9_D04[1], 1), "%)"),
            y = paste0("PCoA2 (", round(eig_A9_D04[2], 1), "%)"),
            color = "Drinking Water Source", fill = "Drinking Water Source") +
  pcoa_theme

# ==========================================================
# D-180
# ==========================================================
tp_val <- "D-180"
ps_tp  <- subset_samples(ps_A9, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_A9_D180 <- distance(ps_tp, method = "bray")
ord_A9_D180  <- ordinate(ps_tp, method = "PCoA", distance = dist_A9_D180)
eig_A9_D180  <- ord_A9_D180$values$Relative_eig * 100
df_A9_D180   <- plot_ordination(ps_tp, ord_A9_D180, justDF = TRUE)
df_A9_D180$WaterSafety <- factor(df_A9_D180$WaterSafety, levels = c("Boiled/Tubewell", "Tap/other sources"))
meta_A9_D180 <- data.frame(sample_data(ps_tp))

perm_A9_D180 <- adonis2(dist_A9_D180 ~ WaterSafety, data = meta_A9_D180,permutations = 999)
lbl_A9_D180  <- paste0("R\u00b2 = ", round(perm_A9_D180$R2[1], 4),"\np = ",     round(perm_A9_D180$`Pr(>F)`[1], 3))

p_A9_D180 <- ggplot(df_A9_D180,
                    aes(Axis.1, Axis.2, color = WaterSafety, fill = WaterSafety)) +
             stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
             geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
             annotate("text", x = Inf, y = Inf, label = lbl_A9_D180,
             hjust = 1.05, vjust = 1.3, fontface = "italic",
             size = 3.8, color = "grey10") +
             scale_color_manual(values = water_colors) +
             scale_fill_manual(values  = water_colors) +
             coord_fixed() +
             labs(caption = "D-180",
             x = paste0("PCoA1 (", round(eig_A9_D180[1], 1), "%)"),
             y = paste0("PCoA2 (", round(eig_A9_D180[2], 1), "%)"),
             color = "Drinking Water Source", fill = "Drinking Water Source") +
         pcoa_theme

# ==========================================================
# Combine & Save
# ==========================================================
fig_A9 <- (p_A9_D01 | p_A9_D04 | p_A9_D180) +plot_layout(guides = "collect") +
        plot_annotation(
     # title = "Beta Diversity (Bray-Curtis) \u2014 Source of Drinking Water (Safe vs Unsafe)",
      theme = theme(plot.title = element_text(hjust = 0.5,face  = "bold",size  = 15))) &
     legend_theme

fig_A9

ggsave(file.path(out_dir, "beta_SdrinWa_SafeVsUnsafe.png"),plot = fig_A9, width = 13, height = 5.5, dpi = 600, bg = "white")

#-----------------------------------------------------------------------------

#Now use of soap---------------------


# ================================================================
# Beta Diversity — Soap at Home (Soap)
# Full phyloseq — NO subsetting
# Two groups: Yes (1) | No (2)
# Three timepoints: D-01 | D-04 | D-180
# ================================================================

library(phyloseq)
library(vegan)
library(ggplot2)
library(patchwork)
rm(list = ls()); gc()
set.seed(123)

# ── Load phyloseq ─────────────────────────────────────────────────
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")
# ── Output directory ──────────────────────────────────────────────
out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/4.BetaDiversity_Metadata/"

# ── Shared theme ──────────────────────────────────────────────────
pcoa_theme <- theme_bw(base_size = 12) +theme(
    # Format the caption to look like a centered, bold title at the bottom
    plot.caption     = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(t = 10)),
    axis.title       = element_text(face  = "bold", size = 11),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    legend.position  = "none")


legend_theme <- theme(
  legend.position  = "top",
  legend.direction = "horizontal",
  legend.title     = element_text(face = "bold", size = 12),
  legend.text      = element_text(size = 11),
  legend.key       = element_rect(fill = "white", color = NA))

# ── Colours ───────────────────────────────────────────────────────
soap_colors <- c("Yes" = "#5BB8C1", "No" = "#E8847A")
# ================================================================
# STEP 1: Relative abundance — full dataset, no subsetting
# ================================================================
ps_full <- transform_sample_counts(Physeq_Species,function(x) x / sum(x))
ps_full <- prune_samples(sample_sums(ps_full) > 0, ps_full)
ps_full <- prune_taxa(taxa_sums(ps_full)   > 0, ps_full)
# ================================================================
# STEP 2: Recode Soap (1=Yes / 2=No)
# ================================================================
sd_soap <- data.frame(sample_data(ps_full))
sd_soap$Soap <- as.numeric(as.character(sd_soap$Soap))
sd_soap$Soap_YN <- ifelse(is.na(sd_soap$Soap), NA,ifelse(sd_soap$Soap == 1, "Yes", "No"))
sd_soap$Soap_YN <- factor(sd_soap$Soap_YN, levels = c("Yes", "No"))
ps_soap <- ps_full
sample_data(ps_soap) <- sample_data(sd_soap)
print(table(sample_data(ps_soap)$TP,sample_data(ps_soap)$Soap_YN))
# ================================================================
# SECTION A — D-01
# ================================================================
tp_val <- "D-01"
ps_tp  <- subset_samples(ps_soap, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)
dist_soap_D01       <- distance(ps_tp, method = "bray")
ord_soap_D01        <- ordinate(ps_tp, method = "PCoA",distance = dist_soap_D01)
eig_soap_D01        <- ord_soap_D01$values$Relative_eig * 100
df_soap_D01         <- plot_ordination(ps_tp, ord_soap_D01,justDF = TRUE)
df_soap_D01$Soap_YN <- factor(df_soap_D01$Soap_YN,levels = c("Yes", "No"))

meta_soap_D01       <- data.frame(sample_data(ps_tp))
perm_soap_D01 <- adonis2(dist_soap_D01 ~ Soap_YN,data = meta_soap_D01,permutations = 999)
lbl_soap_D01  <- paste0("R\u00b2 = ",round(perm_soap_D01$R2[1], 4),"\np = ",round(perm_soap_D01$`Pr(>F)`[1], 3))

p_soap_D01 <- ggplot(df_soap_D01,
                     aes(Axis.1, Axis.2,
                         color = Soap_YN, fill = Soap_YN)) +
              stat_ellipse(geom = "path", linetype = "dashed",linewidth = 0.8) +
              geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
              annotate("text", x = Inf, y = Inf, label = lbl_soap_D01,
              hjust = 1.05, vjust = 1.3, fontface = "italic",
              size = 3.8, color = "grey10") +
              scale_color_manual(values = soap_colors) +
              scale_fill_manual(values  = soap_colors) +
              coord_fixed() +
              labs(caption = "D-01",
              x = paste0("PCoA1 (", round(eig_soap_D01[1], 1), "%)"),
              y = paste0("PCoA2 (", round(eig_soap_D01[2], 1), "%)"),
              color = "Soap at Home", fill = "Soap at Home") +
  pcoa_theme

# ================================================================
# SECTION B — D-04
# ================================================================
tp_val <- "D-04"
ps_tp  <- subset_samples(ps_soap, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_soap_D04       <- distance(ps_tp, method = "bray")
ord_soap_D04        <- ordinate(ps_tp, method = "PCoA",distance = dist_soap_D04)
eig_soap_D04        <- ord_soap_D04$values$Relative_eig * 100
df_soap_D04         <- plot_ordination(ps_tp, ord_soap_D04,justDF = TRUE)
df_soap_D04$Soap_YN <- factor(df_soap_D04$Soap_YN,levels = c("Yes", "No"))
meta_soap_D04       <- data.frame(sample_data(ps_tp))

perm_soap_D04 <- adonis2(dist_soap_D04 ~ Soap_YN,data = meta_soap_D04,permutations = 999)
lbl_soap_D04  <- paste0("R\u00b2 = ",round(perm_soap_D04$R2[1], 4),"\np = ",round(perm_soap_D04$`Pr(>F)`[1], 3))

p_soap_D04 <- ggplot(df_soap_D04,
                     aes(Axis.1, Axis.2,
                         color = Soap_YN, fill = Soap_YN)) +
           stat_ellipse(geom = "path", linetype = "dashed",linewidth = 0.8) +
           geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
           annotate("text", x = Inf, y = Inf, label = lbl_soap_D04,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
           scale_color_manual(values = soap_colors) +
           scale_fill_manual(values  = soap_colors) +
           coord_fixed() +
           labs(caption = "D-04",
           x = paste0("PCoA1 (", round(eig_soap_D04[1], 1), "%)"),
          y = paste0("PCoA2 (", round(eig_soap_D04[2], 1), "%)"),
          color = "Soap at Home", fill = "Soap at Home") +
  pcoa_theme

# ================================================================
# SECTION C — D-180
# ================================================================
tp_val <- "D-180"
ps_tp  <- subset_samples(ps_soap, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_soap_D180       <- distance(ps_tp, method = "bray")
ord_soap_D180        <- ordinate(ps_tp, method = "PCoA",distance = dist_soap_D180)
eig_soap_D180        <- ord_soap_D180$values$Relative_eig * 100
df_soap_D180         <- plot_ordination(ps_tp, ord_soap_D180,justDF = TRUE)
df_soap_D180$Soap_YN <- factor(df_soap_D180$Soap_YN,levels = c("Yes", "No"))
meta_soap_D180       <- data.frame(sample_data(ps_tp))

perm_soap_D180 <- adonis2(dist_soap_D180 ~ Soap_YN,data = meta_soap_D180,permutations = 999)
lbl_soap_D180  <- paste0("R\u00b2 = ",round(perm_soap_D180$R2[1], 4),"\np = ",round(perm_soap_D180$`Pr(>F)`[1], 3))

p_soap_D180 <- ggplot(df_soap_D180,
                      aes(Axis.1, Axis.2,
                          color = Soap_YN, fill = Soap_YN)) +
               stat_ellipse(geom = "path", linetype = "dashed",linewidth = 0.8) +
               geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
               annotate("text", x = Inf, y = Inf, label = lbl_soap_D180,
               hjust = 1.05, vjust = 1.3, fontface = "italic",
               size = 3.8, color = "grey10") +
               scale_color_manual(values = soap_colors) +
               scale_fill_manual(values  = soap_colors) +
               coord_fixed() +
               labs(caption = "D-180",
               x = paste0("PCoA1 (", round(eig_soap_D180[1], 1), "%)"),
               y = paste0("PCoA2 (", round(eig_soap_D180[2], 1), "%)"),
               color = "Soap at Home", fill = "Soap at Home") +
  pcoa_theme

# ================================================================
# COMBINE + SAVE
# ================================================================
fig_soap <- (p_soap_D01 | p_soap_D04 | p_soap_D180) +
  plot_layout(guides = "collect") +
  plot_annotation(
    #title = "Beta Diversity (Bray-Curtis) \u2014 Soap Available at Home",
    theme = theme(
      plot.title = element_text(hjust = 0.5,
                                face  = "bold",
                                size  = 15))) &
  legend_theme

fig_soap

ggsave(
  file.path(out_dir, "beta_Soap.png"),
  plot   = fig_soap,width  = 13,
  height = 5.5,dpi    = 600,bg     = "white")


# ── PERMANOVA summary ─────────────────────────────────────────────
#-----------------------------------------------------------------------------
# ================================================================
# Beta Diversity — Soap Use After Defecation (SoapAfterDefec)
# Step 1: Subset Unique samples
# Step 2: Remove 88 (child age < 2 yrs — not applicable)
# Step 3: Two groups — Yes (1) | No (2)
# Three timepoints: D-01 | D-04 | D-180
# ================================================================

library(phyloseq)
library(vegan)
library(ggplot2)
library(patchwork)
rm(list = ls()); gc()
set.seed(123)

# ── Load phyloseq ─────────────────────────────────────────────────
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")
# ── Output directory ──────────────────────────────────────────────
out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/4.BetaDiversity_Metadata/"
# ── Shared theme ──────────────────────────────────────────────────
pcoa_theme <- theme_bw(base_size = 12) +theme(
    # Format the caption to look like a centered, bold title at the bottom
    plot.caption     = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(t = 10)),
    axis.title       = element_text(face  = "bold", size = 11),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    legend.position  = "none")


legend_theme <- theme(
  legend.position  = "top",
  legend.direction = "horizontal",
  legend.title     = element_text(face = "bold", size = 12),
  legend.text      = element_text(size = 11),
  legend.key       = element_rect(fill = "white", color = NA))

# ── Colours ───────────────────────────────────────────────────────
soap_defec_colors <- c("Yes" = "#5BB8C1", "No" = "#E8847A")
# ================================================================
# STEP 1: Subset Unique samples
# ================================================================
ps_unique <- subset_samples(Physeq_Species, Type == "Unique" & SoapAfterDefec != 88)
ps_unique <- transform_sample_counts(ps_unique,function(x) x / sum(x))
ps_unique <- prune_samples(sample_sums(ps_unique) > 0, ps_unique)
ps_unique <- prune_taxa(taxa_sums(ps_unique)   > 0, ps_unique)
# ================================================================
# STEP 2: Recode SoapAfterDefec — remove 88, keep 1=Yes / 2=No
# ================================================================
sd_sad <- data.frame(sample_data(ps_unique))
sd_sad$SoapAfterDefec <- as.numeric(as.character(sd_sad$SoapAfterDefec))

# 88 = child age < 2 yrs (not applicable) — set to NA and remove
#sd_sad$SoapAfterDefec[sd_sad$SoapAfterDefec == 88] <- NA

sd_sad$Soap_Defec_YN <- ifelse(is.na(sd_sad$SoapAfterDefec), NA,ifelse(sd_sad$SoapAfterDefec == 1, "Yes", "No"))
sd_sad$Soap_Defec_YN <- factor(sd_sad$Soap_Defec_YN,levels = c("Yes", "No"))

sample_data(ps_unique) <- sample_data(sd_sad)
# ================================================================
# STEP 3: Remove samples where SoapAfterDefec == 88 (now NA)
# ================================================================
ps_sad <- subset_samples(ps_unique,!is.na(Soap_Defec_YN))
ps_sad <- prune_taxa(taxa_sums(ps_sad) > 0, ps_sad)

print(table(sample_data(ps_sad)$TP,sample_data(ps_sad)$Soap_Defec_YN))

# ================================================================
# SECTION A — D-01
# ================================================================
tp_val <- "D-01"
ps_tp  <- subset_samples(ps_sad, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_sad_D01            <- distance(ps_tp, method = "bray")
ord_sad_D01             <- ordinate(ps_tp, method = "PCoA",distance = dist_sad_D01)
eig_sad_D01             <- ord_sad_D01$values$Relative_eig * 100
df_sad_D01              <- plot_ordination(ps_tp, ord_sad_D01,justDF = TRUE)
df_sad_D01$Soap_Defec_YN <- factor(df_sad_D01$Soap_Defec_YN,levels = c("Yes", "No"))
meta_sad_D01            <- data.frame(sample_data(ps_tp))

perm_sad_D01 <- adonis2(dist_sad_D01 ~ Soap_Defec_YN,data = meta_sad_D01,permutations = 999)
lbl_sad_D01  <- paste0("R\u00b2 = ",round(perm_sad_D01$R2[1], 4),"\np = ",round(perm_sad_D01$`Pr(>F)`[1], 3))

p_sad_D01 <- ggplot(df_sad_D01,
                    aes(Axis.1, Axis.2,
                        color = Soap_Defec_YN,
                        fill  = Soap_Defec_YN)) +
  stat_ellipse(geom = "path", linetype = "dashed",
               linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_sad_D01,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = soap_defec_colors) +
  scale_fill_manual(values  = soap_defec_colors) +
  coord_fixed() +
  labs(caption = "D-01",
       x = paste0("PCoA1 (", round(eig_sad_D01[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_sad_D01[2], 1), "%)"),
       color = "Soap After Defecation",
       fill  = "Soap After Defecation") +
  pcoa_theme

# ================================================================
# SECTION B — D-04
# ================================================================
tp_val <- "D-04"
ps_tp  <- subset_samples(ps_sad, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_sad_D04            <- distance(ps_tp, method = "bray")
ord_sad_D04             <- ordinate(ps_tp, method = "PCoA",distance = dist_sad_D04)
eig_sad_D04             <- ord_sad_D04$values$Relative_eig * 100
df_sad_D04              <- plot_ordination(ps_tp, ord_sad_D04,justDF = TRUE)
df_sad_D04$Soap_Defec_YN <- factor(df_sad_D04$Soap_Defec_YN,levels = c("Yes", "No"))
meta_sad_D04            <- data.frame(sample_data(ps_tp))

perm_sad_D04 <- adonis2(dist_sad_D04 ~ Soap_Defec_YN,data = meta_sad_D04,permutations = 999)
lbl_sad_D04  <- paste0("R\u00b2 = ",round(perm_sad_D04$R2[1], 4),"\np = ",round(perm_sad_D04$`Pr(>F)`[1], 3))

p_sad_D04 <- ggplot(df_sad_D04,
                    aes(Axis.1, Axis.2,
                        color = Soap_Defec_YN,
                        fill  = Soap_Defec_YN)) +
  stat_ellipse(geom = "path", linetype = "dashed",
               linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_sad_D04,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = soap_defec_colors) +
  scale_fill_manual(values  = soap_defec_colors) +
  coord_fixed() +
  labs(caption = "D-04",
       x = paste0("PCoA1 (", round(eig_sad_D04[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_sad_D04[2], 1), "%)"),
       color = "Soap After Defecation",
       fill  = "Soap After Defecation") +
  pcoa_theme

# ================================================================
# SECTION C — D-180
# ================================================================
tp_val <- "D-180"
ps_tp  <- subset_samples(ps_sad, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_sad_D180            <- distance(ps_tp, method = "bray")
ord_sad_D180             <- ordinate(ps_tp, method = "PCoA",distance = dist_sad_D180)
eig_sad_D180             <- ord_sad_D180$values$Relative_eig * 100
df_sad_D180              <- plot_ordination(ps_tp, ord_sad_D180,justDF = TRUE)
df_sad_D180$Soap_Defec_YN <- factor(df_sad_D180$Soap_Defec_YN,levels = c("Yes", "No"))
meta_sad_D180            <- data.frame(sample_data(ps_tp))

perm_sad_D180 <- adonis2(dist_sad_D180 ~ Soap_Defec_YN,data = meta_sad_D180,permutations = 999)
lbl_sad_D180  <- paste0("R\u00b2 = ",round(perm_sad_D180$R2[1], 4),"\np = ",round(perm_sad_D180$`Pr(>F)`[1], 3))

p_sad_D180 <- ggplot(df_sad_D180,
                     aes(Axis.1, Axis.2,
                         color = Soap_Defec_YN,
                         fill  = Soap_Defec_YN)) +
  stat_ellipse(geom = "path", linetype = "dashed",
               linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_sad_D180,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = soap_defec_colors) +
  scale_fill_manual(values  = soap_defec_colors) +
  coord_fixed() +
  labs(caption = "D-180",
       x = paste0("PCoA1 (", round(eig_sad_D180[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_sad_D180[2], 1), "%)"),
       color = "Soap After Defecation",
       fill  = "Soap After Defecation") +
  pcoa_theme

# ================================================================
# COMBINE + SAVE
# ================================================================
fig_sad <- (p_sad_D01 | p_sad_D04 | p_sad_D180) +plot_layout(guides = "collect") +
  plot_annotation(
    #title = "Beta Diversity (Bray-Curtis) \u2014 Soap Use After Defecation (Unique | Age > 2 yrs)",
    theme = theme(
      plot.title = element_text(hjust = 0.5,
                                face  = "bold",
                                size  = 15))) &
  legend_theme

fig_sad

ggsave(
  file.path(out_dir, "beta_SoapAfterDefec.png"),
  plot   = fig_sad,width  = 13,height = 5.5,dpi    = 600,bg     = "white")

cat("\nSaved: beta_SoapAfterDefec.png\n")
cat("In:   ", out_dir, "\n")

# ── PERMANOVA summary ─────────────────────────────────────────────

# ================================================================
# Beta Diversity — Defecation Type (Defec)
# Full phyloseq — NO subsetting (all samples)
# Two groups: Sanitary (1) | Non-Sanitary (2)
# Three timepoints: D-01 | D-04 | D-180
# ================================================================

library(phyloseq)
library(vegan)
library(ggplot2)
library(patchwork)

rm(list = ls()); gc()
set.seed(123)

# ── Load phyloseq ─────────────────────────────────────────────────
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

# ── Output directory ──────────────────────────────────────────────
out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/4.BetaDiversity_Metadata/"

# ── Shared theme ──────────────────────────────────────────────────
# ── Shared theme ──────────────────────────────────────────────────
pcoa_theme <- theme_bw(base_size = 12) +theme(
    # Format the caption to look like a centered, bold title at the bottom
    plot.caption     = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(t = 10)),
    axis.title       = element_text(face  = "bold", size = 11),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    legend.position  = "none")


legend_theme <- theme(
  legend.position  = "top",
  legend.direction = "horizontal",
  legend.title     = element_text(face = "bold", size = 12),
  legend.text      = element_text(size = 11),
  legend.key       = element_rect(fill = "white", color = NA))

# ── Colours ───────────────────────────────────────────────────────
defec_colors <- c("Sanitary"     = "#5BB8C1", "Non-Sanitary" = "#E8847A")

# ================================================================
# STEP 1: Relative abundance — full dataset, no subsetting
# ================================================================
ps_full <- transform_sample_counts(Physeq_Species,function(x) x / sum(x))
ps_full <- prune_samples(sample_sums(ps_full) > 0, ps_full)
ps_full <- prune_taxa(taxa_sums(ps_full)   > 0, ps_full)

cat(sprintf("Full dataset: %d samples | %d species\n",nsamples(ps_full), ntaxa(ps_full)))

# ================================================================
# STEP 2: Recode Defec (1=Sanitary / other=Non-Sanitary)
# ================================================================
sd_defec <- data.frame(sample_data(ps_full))
sd_defec$Defec <- as.numeric(as.character(sd_defec$Defec))

sd_defec$Defec_YN <- ifelse(is.na(sd_defec$Defec), NA,ifelse(sd_defec$Defec == 1, "Sanitary", "Non-Sanitary"))
sd_defec$Defec_YN <- factor(sd_defec$Defec_YN,levels = c("Sanitary", "Non-Sanitary"))

ps_defec <- ps_full
sample_data(ps_defec) <- sample_data(sd_defec)

print(table(sample_data(ps_defec)$TP,sample_data(ps_defec)$Defec_YN))

# ================================================================
# SECTION A — D-01
# ================================================================
tp_val <- "D-01"
ps_tp  <- subset_samples(ps_defec, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_defec_D01        <- distance(ps_tp, method = "bray")
ord_defec_D01         <- ordinate(ps_tp, method = "PCoA",distance = dist_defec_D01)
eig_defec_D01         <- ord_defec_D01$values$Relative_eig * 100
df_defec_D01          <- plot_ordination(ps_tp, ord_defec_D01,justDF = TRUE)
df_defec_D01$Defec_YN <- factor(df_defec_D01$Defec_YN,levels = c("Sanitary", "Non-Sanitary"))
meta_defec_D01        <- data.frame(sample_data(ps_tp))

perm_defec_D01 <- adonis2(dist_defec_D01 ~ Defec_YN,data = meta_defec_D01,permutations = 999)
lbl_defec_D01  <- paste0("R\u00b2 = ",round(perm_defec_D01$R2[1], 4),"\np = ",round(perm_defec_D01$`Pr(>F)`[1], 3))

p_defec_D01 <- ggplot(df_defec_D01,
                      aes(Axis.1, Axis.2,
                          color = Defec_YN, fill = Defec_YN)) +
  stat_ellipse(geom = "path", linetype = "dashed",
               linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_defec_D01,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = defec_colors) +
  scale_fill_manual(values  = defec_colors) +
  coord_fixed() +
  labs(caption = "D-01",
       x = paste0("PCoA1 (", round(eig_defec_D01[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_defec_D01[2], 1), "%)"),
       color = "Latrine",
       fill  = "Latrine") +
  pcoa_theme


# ================================================================
# SECTION B — D-04
# ================================================================
tp_val <- "D-04"
ps_tp  <- subset_samples(ps_defec, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_defec_D04        <- distance(ps_tp, method = "bray")
ord_defec_D04         <- ordinate(ps_tp, method = "PCoA",
                                  distance = dist_defec_D04)
eig_defec_D04         <- ord_defec_D04$values$Relative_eig * 100
df_defec_D04          <- plot_ordination(ps_tp, ord_defec_D04,
                                         justDF = TRUE)
df_defec_D04$Defec_YN <- factor(df_defec_D04$Defec_YN,levels = c("Sanitary", "Non-Sanitary"))
meta_defec_D04        <- data.frame(sample_data(ps_tp))

perm_defec_D04 <- adonis2(dist_defec_D04 ~ Defec_YN,data = meta_defec_D04,permutations = 999)
lbl_defec_D04  <- paste0("R\u00b2 = ",round(perm_defec_D04$R2[1], 4),"\np = ",round(perm_defec_D04$`Pr(>F)`[1], 3))

p_defec_D04 <- ggplot(df_defec_D04,
                      aes(Axis.1, Axis.2,
                          color = Defec_YN, fill = Defec_YN)) +
  stat_ellipse(geom = "path", linetype = "dashed",
               linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_defec_D04,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = defec_colors) +
  scale_fill_manual(values  = defec_colors) +
  coord_fixed() +
  labs(caption = "D-04",
       x = paste0("PCoA1 (", round(eig_defec_D04[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_defec_D04[2], 1), "%)"),
       color = "Latrine",
       fill  = "Latrine") +
  pcoa_theme

# ================================================================
# SECTION C — D-180
# ================================================================
tp_val <- "D-180"
ps_tp  <- subset_samples(ps_defec, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_defec_D180        <- distance(ps_tp, method = "bray")
ord_defec_D180         <- ordinate(ps_tp, method = "PCoA",distance = dist_defec_D180)
eig_defec_D180         <- ord_defec_D180$values$Relative_eig * 100
df_defec_D180          <- plot_ordination(ps_tp, ord_defec_D180,justDF = TRUE)
df_defec_D180$Defec_YN <- factor(df_defec_D180$Defec_YN,levels = c("Sanitary", "Non-Sanitary"))
meta_defec_D180        <- data.frame(sample_data(ps_tp))

perm_defec_D180 <- adonis2(dist_defec_D180 ~ Defec_YN,data = meta_defec_D180,permutations = 999)
lbl_defec_D180  <- paste0("R\u00b2 = ",round(perm_defec_D180$R2[1], 4),"\np = ",round(perm_defec_D180$`Pr(>F)`[1], 3))

p_defec_D180 <- ggplot(df_defec_D180,
                       aes(Axis.1, Axis.2,
                           color = Defec_YN, fill = Defec_YN)) +
  stat_ellipse(geom = "path", linetype = "dashed",
               linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_defec_D180,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = defec_colors) +
  scale_fill_manual(values  = defec_colors) +
  coord_fixed() +
  labs(caption = "D-180",
       x = paste0("PCoA1 (", round(eig_defec_D180[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_defec_D180[2], 1), "%)"),
       color = "Latrine",
       fill  = "Latrine") +
  pcoa_theme

# ================================================================
# COMBINE + SAVE
# ================================================================
fig_defec <- (p_defec_D01 | p_defec_D04 | p_defec_D180) +plot_layout(guides = "collect") +
  plot_annotation(
    #title = "Beta Diversity (Bray-Curtis) \u2014 Defecation Type (Sanitary vs Non-Sanitary)",
    theme = theme(
      plot.title = element_text(hjust = 0.5,
                                face  = "bold",
                                size  = 15))) &
  legend_theme

fig_defec

ggsave(file.path(out_dir, "beta_Defec.png"),plot   = fig_defec,width  = 13,height = 5.5,dpi    = 600,bg     = "white")

# ================================================================
# Beta Diversity — Vitamin A (VitA) and Zinc Supplementation
# Unique samples only
# Step 1: Subset Unique
# Step 2: Remove 88 (child age > 5 yrs — not applicable)
# Step 3: Two groups — Yes (1) | No (2)
# Three timepoints: D-01 | D-04 | D-180
# Two separate figures: VitA | Zinc
# ================================================================

library(phyloseq)
library(vegan)
library(ggplot2)
library(patchwork)

rm(list = ls()); gc()
set.seed(123)

# ── Load phyloseq ─────────────────────────────────────────────────
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

# ── Output directory ──────────────────────────────────────────────
out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/4.BetaDiversity_Metadata/"

# ── Shared theme ──────────────────────────────────────────────────
pcoa_theme <- theme_bw(base_size = 12) +theme(
    # Format the caption to look like a centered, bold title at the bottom
    plot.caption     = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(t = 10)),
    axis.title       = element_text(face  = "bold", size = 11),
    panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
    panel.grid.minor = element_blank(),
    legend.position  = "none")


legend_theme <- theme(
  legend.position  = "top",
  legend.direction = "horizontal",
  legend.title     = element_text(face = "bold", size = 12),
  legend.text      = element_text(size = 11),
  legend.key       = element_rect(fill = "white", color = NA))

# ── Shared colours ────────────────────────────────────────────────
supp_colors <- c("Yes" = "#5BB8C1", "No" = "#E8847A")

# ================================================================
# STEP 1: Subset Unique + relative abundance
# ================================================================
ps_unique <- subset_samples(Physeq_Species, Type == "Unique" & VitA !=88)
ps_unique <- transform_sample_counts(ps_unique,function(x) x / sum(x))
ps_unique <- prune_samples(sample_sums(ps_unique) > 0, ps_unique)
ps_unique <- prune_taxa(taxa_sums(ps_unique)   > 0, ps_unique)

# ================================================================
# ================================================================
# SECTION VITA — Vitamin A Supplementation
# ================================================================
# ================================================================

# ── Recode VitA: 88 → NA, 1=Yes, 2=No ───────────────────────────
sd_vita <- data.frame(sample_data(ps_unique))
sd_vita$VitA <- as.numeric(as.character(sd_vita$VitA))
sd_vita$VitA[sd_vita$VitA == 88] <- NA
sd_vita$VitA_YN <- ifelse(is.na(sd_vita$VitA), NA,ifelse(sd_vita$VitA == 1, "Yes", "No"))
sd_vita$VitA_YN <- factor(sd_vita$VitA_YN, levels = c("Yes", "No"))
sample_data(ps_unique) <- sample_data(sd_vita)

# ── Remove 88/NA samples ─────────────────────────────────────────
ps_vita <- subset_samples(ps_unique, !is.na(VitA_YN))
ps_vita <- prune_taxa(taxa_sums(ps_vita) > 0, ps_vita)

cat(sprintf("\nVitA — after removing 88/NA: %d samples\n",nsamples(ps_vita)))
cat("=== VitA counts per timepoint ===\n")
print(table(sample_data(ps_vita)$TP,sample_data(ps_vita)$VitA_YN))

# ── D-01 ─────────────────────────────────────────────────────────
tp_val <- "D-01"
ps_tp  <- subset_samples(ps_vita, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_vita_D01        <- distance(ps_tp, method = "bray")
ord_vita_D01         <- ordinate(ps_tp, method = "PCoA",distance = dist_vita_D01)
eig_vita_D01         <- ord_vita_D01$values$Relative_eig * 100
df_vita_D01          <- plot_ordination(ps_tp, ord_vita_D01,justDF = TRUE)
df_vita_D01$VitA_YN  <- factor(df_vita_D01$VitA_YN,levels = c("Yes", "No"))
meta_vita_D01        <- data.frame(sample_data(ps_tp))

perm_vita_D01 <- adonis2(dist_vita_D01 ~ VitA_YN,data = meta_vita_D01, permutations = 999)
lbl_vita_D01  <- paste0("R\u00b2 = ", round(perm_vita_D01$R2[1], 4),"\np = ",    round(perm_vita_D01$`Pr(>F)`[1], 3))

p_vita_D01 <- ggplot(df_vita_D01,
                     aes(Axis.1, Axis.2,
                         color = VitA_YN, fill = VitA_YN)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_vita_D01,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = supp_colors) +
  scale_fill_manual(values  = supp_colors) +
  coord_fixed() +
  labs(caption = "D-01",
       x = paste0("PCoA1 (", round(eig_vita_D01[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_vita_D01[2], 1), "%)"),
       color = "Vitamin A", fill = "Vitamin A") +
  pcoa_theme

# ── D-04 ─────────────────────────────────────────────────────────
tp_val <- "D-04"
ps_tp  <- subset_samples(ps_vita, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_vita_D04        <- distance(ps_tp, method = "bray")
ord_vita_D04         <- ordinate(ps_tp, method = "PCoA",distance = dist_vita_D04)
eig_vita_D04         <- ord_vita_D04$values$Relative_eig * 100
df_vita_D04          <- plot_ordination(ps_tp, ord_vita_D04,justDF = TRUE)
df_vita_D04$VitA_YN  <- factor(df_vita_D04$VitA_YN,levels = c("Yes", "No"))
meta_vita_D04        <- data.frame(sample_data(ps_tp))

perm_vita_D04 <- adonis2(dist_vita_D04 ~ VitA_YN,data = meta_vita_D04, permutations = 999)
lbl_vita_D04  <- paste0("R\u00b2 = ", round(perm_vita_D04$R2[1], 4),"\np = ",    round(perm_vita_D04$`Pr(>F)`[1], 3))

p_vita_D04 <- ggplot(df_vita_D04,
                     aes(Axis.1, Axis.2,
                         color = VitA_YN, fill = VitA_YN)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_vita_D04,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = supp_colors) +
  scale_fill_manual(values  = supp_colors) +
  coord_fixed() +
  labs(caption = "D-04",
       x = paste0("PCoA1 (", round(eig_vita_D04[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_vita_D04[2], 1), "%)"),
       color = "Vitamin A", fill = "Vitamin A") +
  pcoa_theme

# ── D-180 ────────────────────────────────────────────────────────
tp_val <- "D-180"
ps_tp  <- subset_samples(ps_vita, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_vita_D180       <- distance(ps_tp, method = "bray")
ord_vita_D180        <- ordinate(ps_tp, method = "PCoA",distance = dist_vita_D180)
eig_vita_D180        <- ord_vita_D180$values$Relative_eig * 100
df_vita_D180         <- plot_ordination(ps_tp, ord_vita_D180,justDF = TRUE)
df_vita_D180$VitA_YN <- factor(df_vita_D180$VitA_YN,levels = c("Yes", "No"))
meta_vita_D180       <- data.frame(sample_data(ps_tp))

perm_vita_D180 <- adonis2(dist_vita_D180 ~ VitA_YN,data = meta_vita_D180, permutations = 999)
lbl_vita_D180  <- paste0("R\u00b2 = ", round(perm_vita_D180$R2[1], 4),"\np = ",    round(perm_vita_D180$`Pr(>F)`[1], 3))

p_vita_D180 <- ggplot(df_vita_D180,aes(Axis.1, Axis.2,
                          color = VitA_YN, fill = VitA_YN)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_vita_D180,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = supp_colors) +
  scale_fill_manual(values  = supp_colors) +
  coord_fixed() +
  labs(caption = "D-180",
       x = paste0("PCoA1 (", round(eig_vita_D180[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_vita_D180[2], 1), "%)"),
       color = "Vitamin A", fill = "Vitamin A") +
  pcoa_theme

# ── Combine VitA ─────────────────────────────────────────────────
fig_vita <- (p_vita_D01 | p_vita_D04 | p_vita_D180) +plot_layout(guides = "collect") +
  plot_annotation(#title = "Beta Diversity (Bray-Curtis) \u2014 Vitamin A Supplementation (Unique | Age \u22645 yrs)",
    theme = theme(
      plot.title = element_text(hjust = 0.5,
                                face  = "bold",
                                size  = 15))) &
  legend_theme

fig_vita

ggsave(file.path(out_dir, "beta_VitA_Unique.png"),plot = fig_vita, width = 13, height = 5.5,dpi = 600, bg = "white")

# ================================================================
# ================================================================
# SECTION ZINC — Zinc Supplementation
# ================================================================
# ================================================================

# Reload clean unique phyloseq (without VitA recode in sample_data)
ps_unique2 <- subset_samples(Physeq_Species, Type == "Unique" & Zinc !=88)
ps_unique2  <- transform_sample_counts(ps_unique2,function(x) x / sum(x))
ps_unique2  <- prune_samples(sample_sums(ps_unique2) > 0, ps_unique2)
ps_unique2  <- prune_taxa(taxa_sums(ps_unique2)   > 0, ps_unique2)

# ── Recode Zinc: 88 → NA, 1=Yes, 2=No ────────────────────────────
sd_zinc <- data.frame(sample_data(ps_unique2))
sd_zinc$Zinc <- as.numeric(as.character(sd_zinc$Zinc))
sd_zinc$Zinc[sd_zinc$Zinc == 88] <- NA

sd_zinc$Zinc_YN <- ifelse(is.na(sd_zinc$Zinc), NA,ifelse(sd_zinc$Zinc == 1, "Yes", "No"))
sd_zinc$Zinc_YN <- factor(sd_zinc$Zinc_YN, levels = c("Yes", "No"))

sample_data(ps_unique2) <- sample_data(sd_zinc)

# ── Remove 88/NA samples ─────────────────────────────────────────
ps_zinc <- subset_samples(ps_unique2, !is.na(Zinc_YN))
ps_zinc <- prune_taxa(taxa_sums(ps_zinc) > 0, ps_zinc)

cat(sprintf("\nZinc — after removing 88/NA: %d samples\n",nsamples(ps_zinc)))
cat("=== Zinc counts per timepoint ===\n")
print(table(sample_data(ps_zinc)$TP,sample_data(ps_zinc)$Zinc_YN))

# ── D-01 ─────────────────────────────────────────────────────────
tp_val <- "D-01"
ps_tp  <- subset_samples(ps_zinc, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_zinc_D01        <- distance(ps_tp, method = "bray")
ord_zinc_D01         <- ordinate(ps_tp, method = "PCoA",distance = dist_zinc_D01)
eig_zinc_D01         <- ord_zinc_D01$values$Relative_eig * 100
df_zinc_D01          <- plot_ordination(ps_tp, ord_zinc_D01,justDF = TRUE)
df_zinc_D01$Zinc_YN  <- factor(df_zinc_D01$Zinc_YN,levels = c("Yes", "No"))
meta_zinc_D01        <- data.frame(sample_data(ps_tp))

perm_zinc_D01 <- adonis2(dist_zinc_D01 ~ Zinc_YN,data = meta_zinc_D01, permutations = 999)
lbl_zinc_D01  <- paste0("R\u00b2 = ", round(perm_zinc_D01$R2[1], 4),"\np = ",    round(perm_zinc_D01$`Pr(>F)`[1], 3))

p_zinc_D01 <- ggplot(df_zinc_D01,
                     aes(Axis.1, Axis.2,
                         color = Zinc_YN, fill = Zinc_YN)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_zinc_D01,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = supp_colors) +
  scale_fill_manual(values  = supp_colors) +
  coord_fixed() +
  labs(caption = "D-01",
       x = paste0("PCoA1 (", round(eig_zinc_D01[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_zinc_D01[2], 1), "%)"),
       color = "Zinc", fill = "Zinc") +
  pcoa_theme

# ── D-04 ─────────────────────────────────────────────────────────
tp_val <- "D-04"
ps_tp  <- subset_samples(ps_zinc, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_zinc_D04        <- distance(ps_tp, method = "bray")
ord_zinc_D04         <- ordinate(ps_tp, method = "PCoA",distance = dist_zinc_D04)
eig_zinc_D04         <- ord_zinc_D04$values$Relative_eig * 100
df_zinc_D04          <- plot_ordination(ps_tp, ord_zinc_D04,justDF = TRUE)
df_zinc_D04$Zinc_YN  <- factor(df_zinc_D04$Zinc_YN,levels = c("Yes", "No"))
meta_zinc_D04        <- data.frame(sample_data(ps_tp))

perm_zinc_D04 <- adonis2(dist_zinc_D04 ~ Zinc_YN,data = meta_zinc_D04, permutations = 999)
lbl_zinc_D04  <- paste0("R\u00b2 = ", round(perm_zinc_D04$R2[1], 4),"\np = ",    round(perm_zinc_D04$`Pr(>F)`[1], 3))

p_zinc_D04 <- ggplot(df_zinc_D04,
                     aes(Axis.1, Axis.2,
                         color = Zinc_YN, fill = Zinc_YN)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_zinc_D04,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = supp_colors) +
  scale_fill_manual(values  = supp_colors) +
  coord_fixed() +
  labs(caption = "D-04",
       x = paste0("PCoA1 (", round(eig_zinc_D04[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_zinc_D04[2], 1), "%)"),
       color = "Zinc", fill = "Zinc") +
  pcoa_theme

# ── D-180 ────────────────────────────────────────────────────────
tp_val <- "D-180"
ps_tp  <- subset_samples(ps_zinc, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_zinc_D180       <- distance(ps_tp, method = "bray")
ord_zinc_D180        <- ordinate(ps_tp, method = "PCoA",distance = dist_zinc_D180)
eig_zinc_D180        <- ord_zinc_D180$values$Relative_eig * 100
df_zinc_D180         <- plot_ordination(ps_tp, ord_zinc_D180,justDF = TRUE)
df_zinc_D180$Zinc_YN <- factor(df_zinc_D180$Zinc_YN,levels = c("Yes", "No"))
meta_zinc_D180       <- data.frame(sample_data(ps_tp))

perm_zinc_D180 <- adonis2(dist_zinc_D180 ~ Zinc_YN,data = meta_zinc_D180, permutations = 999)
lbl_zinc_D180  <- paste0("R\u00b2 = ", round(perm_zinc_D180$R2[1], 4), "\np = ",    round(perm_zinc_D180$`Pr(>F)`[1], 3))

p_zinc_D180 <- ggplot(df_zinc_D180,
                      aes(Axis.1, Axis.2,
                          color = Zinc_YN, fill = Zinc_YN)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_zinc_D180,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = supp_colors) +
  scale_fill_manual(values  = supp_colors) +
  coord_fixed() +
  labs(caption = "D-180",
       x = paste0("PCoA1 (", round(eig_zinc_D180[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_zinc_D180[2], 1), "%)"),
       color = "Zinc", fill = "Zinc") +
  pcoa_theme

# ── Combine Zinc ─────────────────────────────────────────────────
fig_zinc <- (p_zinc_D01 | p_zinc_D04 | p_zinc_D180) + plot_layout(guides = "collect") +
  plot_annotation(
    #title = "Beta Diversity (Bray-Curtis) \u2014 Zinc Supplementation (Unique | Age \u22645 yrs)",
    theme = theme(
      plot.title = element_text(hjust = 0.5,
                                face  = "bold",
                                size  = 15))) &
  legend_theme

fig_zinc

ggsave(file.path(out_dir, "beta_Zinc_Unique.png"),plot = fig_zinc, width = 13, height = 5.5,dpi = 600, bg = "white")


#-----------------------------------------------------------------------------

#_------------- Stool status--------

#===========================================================================
# Beta Diversity (Bray-Curtis PCoA) — Stool Result: Negative vs Positive
# Subset: Type == "Unique"
# Timepoints: D-01 | D-04 | D-180
#
# Checked against Physeq_Species.rds:
#   781 samples x 12482 taxa
#   sample_data column is "Stool Result"  (note the space -> backticks)
#   values: Negative / V.C 01 El Tor Ogawa / V.C 01 El Tor Inaba, no NAs
#   Unique subset = 148 samples per TP (127 Negative, 21 Positive)
#===========================================================================
library(dplyr)

library(phyloseq)
library(vegan)
library(ggplot2)
library(patchwork)

rm(list = ls()); gc()
set.seed(123)

Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/4.BetaDiversity_Metadata/"

# ── Shared theme ──────────────────────────────────────────────────
pcoa_theme <- theme_bw(base_size = 12) + theme(
  plot.caption     = element_text(hjust = 0.5, face = "bold", size = 13, margin = margin(t = 10)),
  axis.title       = element_text(face  = "bold", size = 11),
  panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
  panel.grid.minor = element_blank(),
  legend.position  = "none")

legend_theme <- theme(
  legend.position  = "top",
  legend.direction = "horizontal",
  legend.title     = element_text(face = "bold", size = 12),
  legend.text      = element_text(size = 11),
  legend.key       = element_rect(fill = "white", color = NA))

# ── Colours ───────────────────────────────────────────────────────
stool_colors <- c("Negative" = "#5BB8C1", "Positive" = "#E8847A")

# ================================================================
# STEP 1: Subset Unique + relative abundance
# ================================================================
ps_unique <- subset_samples(Physeq_Species, Type == "Unique")
ps_unique <- transform_sample_counts(ps_unique, function(x) x / sum(x))
ps_unique <- prune_samples(sample_sums(ps_unique) > 0, ps_unique)
ps_unique <- prune_taxa(taxa_sums(ps_unique)   > 0, ps_unique)

# ================================================================
# STEP 2: Recode Stool Result — Negative vs Positive
# check.names = FALSE keeps the space; without it R renames the
# column to Stool.Result and the line below fails
# ================================================================
sd_stool <- data.frame(sample_data(ps_unique), check.names = FALSE)
sd_stool <- sd_stool %>% 
  mutate(StoolStatus = ifelse(`Stool.Result` == "Negative", "Negative", "Positive"))

colnames(sd_stool)
print(table(sd_stool$StoolStatus, useNA = "ifany"))

sd_stool$StoolStatus <- factor(sd_stool$StoolStatus, levels = c("Negative", "Positive"))

# audit the mapping

sample_data(ps_unique) <- sample_data(sd_stool)
ps_stool <- ps_unique

print(table(sample_data(ps_stool)$TP, sample_data(ps_stool)$StoolStatus))

# ================================================================
# SECTION A — D-01
# ================================================================
tp_val <- "D-01"
ps_tp  <- subset_samples(ps_stool, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_stool_D01           <- distance(ps_tp, method = "bray")
ord_stool_D01            <- ordinate(ps_tp, method = "PCoA", distance = dist_stool_D01)
eig_stool_D01            <- ord_stool_D01$values$Relative_eig * 100
df_stool_D01             <- plot_ordination(ps_tp, ord_stool_D01, justDF = TRUE)
df_stool_D01$StoolStatus <- factor(df_stool_D01$StoolStatus, levels = c("Negative", "Positive"))
meta_stool_D01           <- data.frame(sample_data(ps_tp))

perm_stool_D01 <- adonis2(dist_stool_D01 ~ StoolStatus, data = meta_stool_D01, permutations = 999)
lbl_stool_D01  <- paste0("R\u00b2 = ", round(perm_stool_D01$R2[1], 4),
                         "\np = ",     round(perm_stool_D01$`Pr(>F)`[1], 3))

p_stool_D01 <- ggplot(df_stool_D01,
                      aes(Axis.1, Axis.2, color = StoolStatus, fill = StoolStatus)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_stool_D01,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = stool_colors) +
  scale_fill_manual(values  = stool_colors) +
  coord_fixed() +
  labs(caption = "D-01",
       x = paste0("PCoA1 (", round(eig_stool_D01[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_stool_D01[2], 1), "%)"),
       color = "Stool Result", fill = "Stool Result") +
  pcoa_theme

# ================================================================
# SECTION B — D-04
# ================================================================
tp_val <- "D-04"
ps_tp  <- subset_samples(ps_stool, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_stool_D04           <- distance(ps_tp, method = "bray")
ord_stool_D04            <- ordinate(ps_tp, method = "PCoA", distance = dist_stool_D04)
eig_stool_D04            <- ord_stool_D04$values$Relative_eig * 100
df_stool_D04             <- plot_ordination(ps_tp, ord_stool_D04, justDF = TRUE)
df_stool_D04$StoolStatus <- factor(df_stool_D04$StoolStatus, levels = c("Negative", "Positive"))
meta_stool_D04           <- data.frame(sample_data(ps_tp))

perm_stool_D04 <- adonis2(dist_stool_D04 ~ StoolStatus, data = meta_stool_D04, permutations = 999)
lbl_stool_D04  <- paste0("R\u00b2 = ", round(perm_stool_D04$R2[1], 4),
                         "\np = ",     round(perm_stool_D04$`Pr(>F)`[1], 3))

p_stool_D04 <- ggplot(df_stool_D04,
                      aes(Axis.1, Axis.2, color = StoolStatus, fill = StoolStatus)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_stool_D04,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = stool_colors) +
  scale_fill_manual(values  = stool_colors) +
  coord_fixed() +
  labs(caption = "D-04",
       x = paste0("PCoA1 (", round(eig_stool_D04[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_stool_D04[2], 1), "%)"),
       color = "Stool Result", fill = "Stool Result") +
  pcoa_theme

# ================================================================
# SECTION C — D-180
# ================================================================
tp_val <- "D-180"
ps_tp  <- subset_samples(ps_stool, TP == tp_val)
ps_tp  <- prune_taxa(taxa_sums(ps_tp) > 0, ps_tp)

dist_stool_D180           <- distance(ps_tp, method = "bray")
ord_stool_D180            <- ordinate(ps_tp, method = "PCoA", distance = dist_stool_D180)
eig_stool_D180            <- ord_stool_D180$values$Relative_eig * 100
df_stool_D180             <- plot_ordination(ps_tp, ord_stool_D180, justDF = TRUE)
df_stool_D180$StoolStatus <- factor(df_stool_D180$StoolStatus, levels = c("Negative", "Positive"))
meta_stool_D180           <- data.frame(sample_data(ps_tp))

perm_stool_D180 <- adonis2(dist_stool_D180 ~ StoolStatus, data = meta_stool_D180, permutations = 999)
lbl_stool_D180  <- paste0("R\u00b2 = ", round(perm_stool_D180$R2[1], 4),
                          "\np = ",     round(perm_stool_D180$`Pr(>F)`[1], 3))

p_stool_D180 <- ggplot(df_stool_D180,
                       aes(Axis.1, Axis.2, color = StoolStatus, fill = StoolStatus)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = lbl_stool_D180,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(values = stool_colors) +
  scale_fill_manual(values  = stool_colors) +
  coord_fixed() +
  labs(caption = "D-180",
       x = paste0("PCoA1 (", round(eig_stool_D180[1], 1), "%)"),
       y = paste0("PCoA2 (", round(eig_stool_D180[2], 1), "%)"),
       color = "Stool Result", fill = "Stool Result") +
  pcoa_theme

# ================================================================
# COMBINE + SAVE
# ================================================================

fig_stool <- (p_stool_D01 | p_stool_D04 | p_stool_D180) +
  plot_layout(guides = "collect") +
  plot_annotation(
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 15))) &
  legend_theme &
  labs(color = expression(bolditalic("Vibrio cholerae")),
       fill  = expression(bolditalic("Vibrio cholerae")))
fig_stool

ggsave(file.path(out_dir, "beta_StoolResult_Unique.png"),
       plot = fig_stool, width = 13, height = 5.5, dpi = 600, bg = "white")

# ================================================================
# PERMANOVA SUMMARY
# ================================================================
perm_summary_stool <- data.frame(
  TP = c("D-01", "D-04", "D-180"),
  R2 = c(perm_stool_D01$R2[1],       perm_stool_D04$R2[1],       perm_stool_D180$R2[1]),
  F  = c(perm_stool_D01$F[1],        perm_stool_D04$F[1],        perm_stool_D180$F[1]),
  p  = c(perm_stool_D01$`Pr(>F)`[1], perm_stool_D04$`Pr(>F)`[1], perm_stool_D180$`Pr(>F)`[1]))
perm_summary_stool$p_BH <- p.adjust(perm_summary_stool$p, method = "BH")
print(perm_summary_stool)

write.csv(perm_summary_stool,
          file.path(out_dir, "PERMANOVA_StoolResult_Unique.csv"), row.names = FALSE)

# ================================================================
