#------------------- Set Directory------------------------------------------------
setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/3.1.Beta_Div_Age")
getwd()
#---------------------------------------------------------------------------------
#-----------------load packages----------------------------------------------------
#-----------------------------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(scales)
library(grid)
library(stringr)
library(tibble)
library(phyloseq)
#-----------------------------------------------------------------------------
list.files()
rm(list = ls());gc()
#dev.off()
Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv",check.names = F)
dim(Merged_Meta)
#------------------------------------
#-------------------------- Done -----------------------------------------------------
library(vegan)
library(dplyr)
library(stringr)
library(tibble)
library(stringr)
library(phyloseq)
#--------------------------------Merge the data--------------------------------------------------------
Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv",check.names = F)
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")
#--------------------------------------------------------------------------
Physeq_Species_TC <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species_transform_sample_counts.rds")
#---------------------------------------------------------------------------
Physeq_Species_LF <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species_LF.rds")
#===========================================================================================================================
#-------------------Beta Diversity from phyloseq---------------------------------================================================
#-----------------------------------------------------------------------------------------------------------
#---------beta diversity interaction model in r ------------------------------------
#Using adonis and betadisper from the vegan R package to compare groups (CC208)
#https://www.youtube.com/watch?v=oLf0EpMJ4yA&t=61s
# rarefication and normalization'
#https://www.youtube.com/watch?v=ht3AX5uZTTQ
#https://youtu.be/t5qXPIS-ECU?si=0wIXtjPy3wamCYA3

#Complementary Analysis: After finding significant interactions in PERMANOVA, researchers often use the betadisper() function to test if the differences are due to community centroids or variance (dispersion). 

#https://cran.r-project.org/web/packages/hagis/vignettes/betadiversity.html
#https://www.youtube.com/watch?v=oLf0EpMJ4yA&t=61


#---------------------Beta Diversity (Age specific)----------------------------------------------------------+
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

#==========================================================
# 🔹 1. Subset phyloseq object (Unique only)
#==========================================================
Phyloseq_sp_Uni_Age <- subset_samples(Physeq_Species, Type == "Unique")
Phyloseq_sp_Uni_Age <- transform_sample_counts(Phyloseq_sp_Uni_Age, function(x) x / sum(x))

# Remove empty samples/taxa
Phyloseq_sp_Uni_Age <- prune_samples(sample_sums(Phyloseq_sp_Uni_Age) > 0, Phyloseq_sp_Uni_Age)
Phyloseq_sp_Uni_Age <- prune_taxa(taxa_sums(Phyloseq_sp_Uni_Age) > 0, Phyloseq_sp_Uni_Age)

# ==========================================================
# 🔹 2. Fix metadata (VERY IMPORTANT)
#==========================================================
sample_data(Phyloseq_sp_Uni_Age)$Age_Group <- factor(sample_data(Phyloseq_sp_Uni_Age)$Age_Group,levels = c("1-4 years", ">=5 years"))

# Check balance
table(sample_data(Phyloseq_sp_Uni_Age)$Age_Group)

# ==========================================================
# 🔹 3. Distance matrix
#==========================================================
age_bray_dist <- distance(Phyloseq_sp_Uni_Age, method = "bray")

# ==========================================================
# 🔹 4. PCoA Ordination
#==========================================================
age_ord_bray <- ordinate(Phyloseq_sp_Uni_Age, method = "PCoA", distance = age_bray_dist)

#==========================================================
# 🔹 5. Extract Eigenvalues
#==========================================================
age_eig_vals <- age_ord_bray$values$Relative_eig * 100

#==========================================================
# 🔹 6. Extract Plot Data
#==========================================================
age_ord_df  <- plot_ordination(Phyloseq_sp_Uni_Age, age_ord_bray, justDF = TRUE)
age_meta_df <- data.frame(sample_data(Phyloseq_sp_Uni_Age))

# Ensure factor order
age_ord_df$TP        <- factor(age_ord_df$TP, levels = c("D-01", "D-04", "D-180"))
age_ord_df$Age_Group <- factor(age_ord_df$Age_Group, levels = c("1-4 years", ">=5 years"))

#==========================================================
# 🔹 7. Two-Way PERMANOVA (Age_Group * TP)
#==========================================================
library(vegan)
age_permanova_res <- adonis2(age_bray_dist ~ Age_Group * TP,
                             data         = age_meta_df,
                             permutations = 999,
                             by           = "terms",
                              strata = age_meta_df$CAZ_HH)
print(age_permanova_res)
# Row 1 = Age_Group
# Row 2 = TP
# Row 3 = Age_Group:TP  <-- interaction term

#==========================================================
# 🔹 8. Format p-value helper
#==========================================================
age_format_p <- function(p) {
  if (is.na(p)) return("NA")
  if (round(p, 3) == 0) "< 0.001" else as.character(round(p, 3))
}

# ==========================================================
# 🔹 9. PERMANOVA annotation label (interaction term only)
# ==========================================================
age_label_stats <- paste0(
  "Age \u00d7 TP\n",
  "R\u00b2 = ", round(age_permanova_res$R2[3], 4),
  "\np = ",     age_format_p(age_permanova_res$`Pr(>F)`[3])
)

# ==========================================================
# 🔹 10. Colors & Shapes
# ==========================================================
age_tp_colors <- c("D-01"  = "#5BB8C1",
                   "D-04"  = "#7CCD7C",
                   "D-180" = "#EE6AA7")

age_tp_fills  <- c("D-01"  = "#5BB8C1",
                   "D-04"  = "#7CCD7C",
                   "D-180" = "#EE6AA7")

age_group_shapes <- c("1-4 years"  = 21,
                      ">=5 years"  = 24)

# ==========================================================
# 🔹 11. Plot
# ==========================================================
age_beta_plot <- ggplot(age_ord_df, aes(x     = Axis.1,
                                        y     = Axis.2,
                                        color = TP,
                                        fill  = TP,
                                        shape = Age_Group)) +
  
  # Ellipse per TP group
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
  
  # Main points
  geom_point(size   = 2.8,
             alpha  = 0.88,
             stroke = 0.75) +
  
  # PERMANOVA stats — top right
  annotate("text",
           x        = Inf, y = Inf,
           label    = age_label_stats,
           hjust    = 1.08, vjust = 1.2,
           size     = 3.6,
           fontface = "italic",
           family   = "mono",
           color    = "grey10") +
  
  # Axis & legend labels
  labs(title = "Beta Diversity \u2014 Bray-Curtis Distance",
       x     = paste0("PCoA1 (", round(age_eig_vals[1], 1), "%)"),
       y     = paste0("PCoA2 (", round(age_eig_vals[2], 1), "%)"),
       color = "Time Point",
       fill  = "Time Point",
       shape = "Age Group") +
  
  # Scales
  scale_color_manual(values = age_tp_colors) +
  scale_fill_manual(values  = age_tp_fills)  +
  scale_shape_manual(values = age_group_shapes) +
  
  # Legend
  guides(
    color = guide_legend(
      override.aes   = list(size   = 4.5,
                            shape  = 21,
                            stroke = 0.7,
                            fill   = unname(age_tp_fills)),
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
  
 # ==========================================================
# Theme
# ==========================================================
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

# ==========================================================
# Show & Save
# ==========================================================
age_beta_plot

ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/3.1.Beta_Div_Age/age_beta_bray_Age_TP.png",
       plot   = age_beta_plot,
       width  = 8,
       height = 7,
       dpi    = 600,
       bg     = "white")

#========================================================================================================
# Beta diversity at different daypoints of age group regardless of treatment
#per-timepoint treatment test — free permutation is valid here
# (one sample per household per timepoint)
# ==========================================================
# 🔹 Subset by Time Point — Age Group Analysis
# ==========================================================
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

# ==========================================================
# 🔹 1. Subset phyloseq object (Unique only)
# ==========================================================
Phyloseq_sp_Uni_Age <- subset_samples(Physeq_Species, Type == "Unique")
Phyloseq_sp_Uni_Age <- transform_sample_counts(Phyloseq_sp_Uni_Age, function(x) x / sum(x))

# Remove empty samples/taxa
Phyloseq_sp_Uni_Age <- prune_samples(sample_sums(Phyloseq_sp_Uni_Age) > 0, Phyloseq_sp_Uni_Age)
Phyloseq_sp_Uni_Age <- prune_taxa(taxa_sums(Phyloseq_sp_Uni_Age) > 0, Phyloseq_sp_Uni_Age)

# ✅ D-01
age_physeq_D01 <- subset_samples(Phyloseq_sp_Uni_Age, TP == "D-01")
age_physeq_D01 <- prune_taxa(taxa_sums(age_physeq_D01) > 0, age_physeq_D01)

age_dist_D01   <- distance(age_physeq_D01, method = "bray")
age_ord_D01    <- ordinate(age_physeq_D01, method = "PCoA", distance = age_dist_D01)

age_eig_D01    <- age_ord_D01$values$Relative_eig * 100
age_ord_df_D01 <- plot_ordination(age_physeq_D01, age_ord_D01, justDF = TRUE)
age_meta_D01   <- data.frame(sample_data(age_physeq_D01))

age_ord_df_D01$Age_Group <- factor(age_ord_df_D01$Age_Group,
                                   levels = c("1-4 years", ">=5 years"))

age_perm_D01 <- adonis2(age_dist_D01 ~ Age_Group,
                        data         = age_meta_D01,
                        permutations = 999)

age_label_D01 <- paste0("R\u00b2 = ", round(age_perm_D01$R2[1], 4), "\n",
                        "p = ",      round(age_perm_D01$`Pr(>F)`[1], 3))

# ==========================================================
# ✅ D-04
# ==========================================================
age_physeq_D04 <- subset_samples(Phyloseq_sp_Uni_Age, TP == "D-04")
age_physeq_D04 <- prune_taxa(taxa_sums(age_physeq_D04) > 0, age_physeq_D04)

age_dist_D04   <- distance(age_physeq_D04, method = "bray")
age_ord_D04    <- ordinate(age_physeq_D04, method = "PCoA", distance = age_dist_D04)

age_eig_D04    <- age_ord_D04$values$Relative_eig * 100
age_ord_df_D04 <- plot_ordination(age_physeq_D04, age_ord_D04, justDF = TRUE)
age_meta_D04   <- data.frame(sample_data(age_physeq_D04))

age_ord_df_D04$Age_Group <- factor(age_ord_df_D04$Age_Group,
                                   levels = c("1-4 years", ">=5 years"))

age_perm_D04 <- adonis2(age_dist_D04 ~ Age_Group,
                        data         = age_meta_D04,
                        permutations = 999)

age_label_D04 <- paste0("R\u00b2 = ", round(age_perm_D04$R2[1], 4), "\n",
                        "p = ",      round(age_perm_D04$`Pr(>F)`[1], 3))

# ==========================================================
# ✅ D-180
# ==========================================================
age_physeq_D180 <- subset_samples(Phyloseq_sp_Uni_Age, TP == "D-180")
age_physeq_D180 <- prune_taxa(taxa_sums(age_physeq_D180) > 0, age_physeq_D180)

age_dist_D180   <- distance(age_physeq_D180, method = "bray")
age_ord_D180    <- ordinate(age_physeq_D180, method = "PCoA", distance = age_dist_D180)

age_eig_D180    <- age_ord_D180$values$Relative_eig * 100
age_ord_df_D180 <- plot_ordination(age_physeq_D180, age_ord_D180, justDF = TRUE)
age_meta_D180   <- data.frame(sample_data(age_physeq_D180))

age_ord_df_D180$Age_Group <- factor(age_ord_df_D180$Age_Group,
                                    levels = c("1-4 years", ">=5 years"))

age_perm_D180 <- adonis2(age_dist_D180 ~ Age_Group,
                         data         = age_meta_D180,
                         permutations = 999)

age_label_D180 <- paste0("R\u00b2 = ", round(age_perm_D180$R2[1], 4), "\n",
                         "p = ",      round(age_perm_D180$`Pr(>F)`[1], 3))

# ==========================================================
# 🎨 Shared Colors for Age Group
# ==========================================================
age_group_colors <- c("1-4 years"  = "#5BB8C1",
                      ">=5 years"  = "#E8847A")

# ==========================================================
# ✅ Plot D-01
# ==========================================================
age_plot_D01 <- ggplot(age_ord_df_D01,
                       aes(Axis.1, Axis.2,
                           color = Age_Group,
                           fill  = Age_Group)) +
  stat_ellipse(geom     = "path",
               linetype = "dashed") +
  geom_point(shape = 21,
             size  = 2.8,
             alpha = 0.9) +
  annotate("text",
           x        = Inf, y = Inf,
           label    = age_label_D01,
           hjust    = 1.05, vjust = 1.3,
           fontface = "italic",
           size     = 3.8) +
  scale_color_manual(values = age_group_colors) +
  scale_fill_manual(values  = age_group_colors) +
  coord_fixed() +
  labs(caption  = "D-01",
       x      = paste0("PCoA1 (", round(age_eig_D01[1], 1), "%)"),
       y      = paste0("PCoA2 (", round(age_eig_D01[2], 1), "%)"),
       color  = "Age Group",
       fill   = "Age Group") +
  theme_bw() +
  theme(legend.position = "none",
        plot.caption    = element_text(hjust = 0.5, face = "bold", size = 13,
                                       margin = margin(t = 8)))  # <-- was plot.title

age_plot_D01

# ==========================================================
# ✅ Plot D-04
# ==========================================================
age_plot_D04 <- ggplot(age_ord_df_D04,
                       aes(Axis.1, Axis.2,
                           color = Age_Group,
                           fill  = Age_Group)) +
  stat_ellipse(geom     = "path",
               linetype = "dashed") +
  geom_point(shape = 21,
             size  = 2.8,
             alpha = 0.9) +
  annotate("text",
           x        = Inf, y = Inf,
           label    = age_label_D04,
           hjust    = 1.05, vjust = 1.3,
           fontface = "italic",
           size     = 3.8) +
  scale_color_manual(values = age_group_colors) +
  scale_fill_manual(values  = age_group_colors) +
  coord_fixed() +
  labs(caption  = "D-04",
       x      = paste0("PCoA1 (", round(age_eig_D04[1], 1), "%)"),
       y      = paste0("PCoA2 (", round(age_eig_D04[2], 1), "%)"),
       color  = "Age Group",
       fill   = "Age Group") +
  theme_bw() +
  theme(legend.position = "none",
        plot.caption    = element_text(hjust = 0.5, face = "bold", size = 13,
                                       margin = margin(t = 8)))  # <-- was plot.title

age_plot_D04

# ==========================================================
# ✅ Plot D-180
# ==========================================================
age_plot_D180 <- ggplot(age_ord_df_D180,
                        aes(Axis.1, Axis.2,
                            color = Age_Group,
                            fill  = Age_Group)) +
  stat_ellipse(geom     = "path",
               linetype = "dashed") +
  geom_point(shape = 21,
             size  = 2.8,
             alpha = 0.9) +
  annotate("text",
           x        = Inf, y = Inf,
           label    = age_label_D180,
           hjust    = 1.05, vjust = 1.3,
           fontface = "italic",
           size     = 3.8) +
  scale_color_manual(values = age_group_colors) +
  scale_fill_manual(values  = age_group_colors) +
  coord_fixed() +
  labs(caption  = "D-180",
       x      = paste0("PCoA1 (", round(age_eig_D180[1], 1), "%)"),
       y      = paste0("PCoA2 (", round(age_eig_D180[2], 1), "%)"),
       color  = "Age Group",
       fill   = "Age Group") +
  theme_bw() +
  theme(legend.position = "none",
        plot.caption    = element_text(hjust = 0.5, face = "bold", size = 13,
                                       margin = margin(t = 8)))  # <-- was plot.title

age_plot_D180

# ==========================================================
# 🔹 Combine with single shared legend on top
# ==========================================================
library(patchwork)

age_combined_plot <- (age_plot_D01 | age_plot_D04 | age_plot_D180) +
  plot_layout(guides = "collect") &
  theme(legend.position  = "top",
        legend.direction = "horizontal",
        legend.title     = element_text(face = "bold", size = 12),
        legend.text      = element_text(size = 12),
        legend.key       = element_rect(fill = "white", color = NA))

age_combined_plot

# ==========================================================
# 💾 Save
# ==========================================================
ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/3.1.Beta_Div_Age/age_beta_bray_combined.png",
       plot   = age_combined_plot,
       width  = 11,
       height = 5.5,
       dpi    = 600,
       bg     = "white")

#=================================================================================================


#==============================================================================================





#-------------------------- beta diversity for unique samples and age group and treatment for each daypoints----

#==========================================================
# Beta Diversity — Treatment effect within each Age Group
# Pipeline 1: Unique + 1-4 years
# Pipeline 2: Unique + >=5 years
#==========================================================

library(phyloseq)
library(vegan)
library(ggplot2)
library(patchwork)

Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

#==========================================================
# 🎨 Shared Treatment Colors
# ==========================================================
trt_colors <- c("Placebo"      = "#E8847A",
                "Azithromycin" = "#5BB8C1")

# ==========================================================
# ██████████████████████████████████████████████████████████
# PIPELINE 1 — Unique + 1-4 years
# ██████████████████████████████████████████████████████████
# ==========================================================

#--- Subset --------------------------------------------------------
ps_14 <- subset_samples(Physeq_Species, Type == "Unique" & Age_Group == "1-4 years")
ps_14 <- transform_sample_counts(ps_14, function(x) x / sum(x))
ps_14 <- prune_samples(sample_sums(ps_14) > 0, ps_14)
ps_14 <- prune_taxa(taxa_sums(ps_14) > 0, ps_14)

sample_data(ps_14)$Treatmentcode <- factor(
  sample_data(ps_14)$Treatmentcode,
  levels = c("Placebo", "Azithromycin")
)
sample_data(ps_14)$TP <- factor(
  sample_data(ps_14)$TP,
  levels = c("D-01", "D-04", "D-180")
)

# Check
cat("=== 1-4 years — sample counts ===\n")
print(table(sample_data(ps_14)$TP, sample_data(ps_14)$Treatmentcode))

# ---------- D-01 ----------
ps_14_D01  <- subset_samples(ps_14, TP == "D-01")
ps_14_D01  <- prune_taxa(taxa_sums(ps_14_D01) > 0, ps_14_D01)

dist_14_D01   <- distance(ps_14_D01, method = "bray")
ord_14_D01    <- ordinate(ps_14_D01, method = "PCoA", distance = dist_14_D01)
eig_14_D01    <- ord_14_D01$values$Relative_eig * 100
df_14_D01     <- plot_ordination(ps_14_D01, ord_14_D01, justDF = TRUE)
meta_14_D01   <- data.frame(sample_data(ps_14_D01))
df_14_D01$Treatmentcode <- factor(df_14_D01$Treatmentcode,
                                  levels = c("Placebo", "Azithromycin"))

perm_14_D01   <- adonis2(dist_14_D01 ~ Treatmentcode,
                         data = meta_14_D01, permutations = 999)
label_14_D01  <- paste0("R\u00b2 = ", round(perm_14_D01$R2[1], 4),
                        "\np = ",    round(perm_14_D01$`Pr(>F)`[1], 3))

# ---------- D-04 ----------
ps_14_D04  <- subset_samples(ps_14, TP == "D-04")
ps_14_D04  <- prune_taxa(taxa_sums(ps_14_D04) > 0, ps_14_D04)

dist_14_D04   <- distance(ps_14_D04, method = "bray")
ord_14_D04    <- ordinate(ps_14_D04, method = "PCoA", distance = dist_14_D04)
eig_14_D04    <- ord_14_D04$values$Relative_eig * 100
df_14_D04     <- plot_ordination(ps_14_D04, ord_14_D04, justDF = TRUE)
meta_14_D04   <- data.frame(sample_data(ps_14_D04))
df_14_D04$Treatmentcode <- factor(df_14_D04$Treatmentcode,
                                  levels = c("Placebo", "Azithromycin"))

perm_14_D04   <- adonis2(dist_14_D04 ~ Treatmentcode,
                         data = meta_14_D04, permutations = 999)
label_14_D04  <- paste0("R\u00b2 = ", round(perm_14_D04$R2[1], 4),
                        "\np = ",    round(perm_14_D04$`Pr(>F)`[1], 3))

#---------- D-180 ----------
ps_14_D180 <- subset_samples(ps_14, TP == "D-180")
ps_14_D180 <- prune_taxa(taxa_sums(ps_14_D180) > 0, ps_14_D180)

dist_14_D180  <- distance(ps_14_D180, method = "bray")
ord_14_D180   <- ordinate(ps_14_D180, method = "PCoA", distance = dist_14_D180)
eig_14_D180   <- ord_14_D180$values$Relative_eig * 100
df_14_D180    <- plot_ordination(ps_14_D180, ord_14_D180, justDF = TRUE)
meta_14_D180  <- data.frame(sample_data(ps_14_D180))
df_14_D180$Treatmentcode <- factor(df_14_D180$Treatmentcode,
                                   levels = c("Placebo", "Azithromycin"))

perm_14_D180  <- adonis2(dist_14_D180 ~ Treatmentcode,
                         data = meta_14_D180, permutations = 999)
label_14_D180 <- paste0("R\u00b2 = ", round(perm_14_D180$R2[1], 4),
                        "\np = ",    round(perm_14_D180$`Pr(>F)`[1], 3))

# ---------- Plots — 1-4 years ----------
plot_14_D01 <- ggplot(df_14_D01,
                      aes(Axis.1, Axis.2,
                          color = Treatmentcode,
                          fill  = Treatmentcode)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = label_14_D01,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(name= NULL,values = trt_colors) +
  scale_fill_manual(name= NULL,values  = trt_colors) +
  coord_fixed() +
  labs(caption  = "D-01",
       x     = paste0("PCoA1 (", round(eig_14_D01[1], 1), "%)"),
       y     = paste0("PCoA2 (", round(eig_14_D01[2], 1), "%)"),
       color = "Treatment", fill = "Treatment") +
  theme_bw(base_size = 12) +
  theme(plot.caption    = element_text(hjust = 0.5, face = "bold", size = 13,
                                       margin = margin(t = 8)),  
        axis.title       = element_text(face = "bold", size = 11),
        panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
        panel.grid.minor = element_blank(),
        legend.position  = "none")

plot_14_D01

plot_14_D04 <- ggplot(df_14_D04,
                      aes(Axis.1, Axis.2,
                          color = Treatmentcode,
                          fill  = Treatmentcode)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = label_14_D04,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(name= NULL,values = trt_colors) +
  scale_fill_manual(name= NULL,values  = trt_colors) +
  coord_fixed() +
  labs(caption = "D-04",
       x     = paste0("PCoA1 (", round(eig_14_D04[1], 1), "%)"),
       y     = paste0("PCoA2 (", round(eig_14_D04[2], 1), "%)"),
       color = "Treatment", fill = "Treatment") +
  theme_bw(base_size = 12) +
  theme(plot.caption    = element_text(hjust = 0.5, face = "bold", size = 13,
                                       margin = margin(t = 8)),
        axis.title       = element_text(face = "bold", size = 11),
        panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
        panel.grid.minor = element_blank(),
        legend.position  = "none")

plot_14_D180 <- ggplot(df_14_D180,
                       aes(Axis.1, Axis.2,
                           color = Treatmentcode,
                           fill  = Treatmentcode)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = label_14_D180,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(name= NULL,values = trt_colors) +
  scale_fill_manual(name= NULL,values  = trt_colors) +
  coord_fixed() +
  labs(caption  = "D-180",
       x     = paste0("PCoA1 (", round(eig_14_D180[1], 1), "%)"),
       y     = paste0("PCoA2 (", round(eig_14_D180[2], 1), "%)"),
       color = "Treatment", fill = "Treatment") +
  theme_bw(base_size = 12) +
  theme(plot.caption    = element_text(hjust = 0.5, face = "bold", size = 13,
                                       margin = margin(t = 8)),
        axis.title       = element_text(face = "bold", size = 11),
        panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
        panel.grid.minor = element_blank(),
        legend.position  = "none")

#---------- Combine — 1-4 years ----------
fig_14 <- (plot_14_D01 | plot_14_D04 | plot_14_D180) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Age Group: 1\u20134 Years",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 15))
  ) &
  theme(legend.position  = "top",
        legend.direction = "horizontal",
        legend.title     = element_text(face = "bold", size = 12),
        legend.text      = element_text(size = 11),
        legend.key       = element_rect(fill = "white", color = NA))

fig_14

ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/3.1.Beta_Div_Age/beta_trt_age1to4.png",
       plot = fig_14, width = 13, height = 5.5, dpi = 600, bg = "white")


#==========================================================
# ██████████████████████████████████████████████████████████
# PIPELINE 2 — Unique + >=5 years
# ██████████████████████████████████████████████████████████
# ==========================================================

# --- Subset ---
ps_5p <- subset_samples(Physeq_Species, Type == "Unique" & Age_Group == ">=5 years")
ps_5p <- transform_sample_counts(ps_5p, function(x) x / sum(x))
ps_5p <- prune_samples(sample_sums(ps_5p) > 0, ps_5p)
ps_5p <- prune_taxa(taxa_sums(ps_5p) > 0, ps_5p)

sample_data(ps_5p)$Treatmentcode <- factor(
  sample_data(ps_5p)$Treatmentcode,
  levels = c("Placebo", "Azithromycin")
)
sample_data(ps_5p)$TP <- factor(
  sample_data(ps_5p)$TP,
  levels = c("D-01", "D-04", "D-180")
)

# Check
cat("=== >=5 years — sample counts ===\n")
print(table(sample_data(ps_5p)$TP, sample_data(ps_5p)$Treatmentcode))

#---------- D-01 ----------
ps_5p_D01  <- subset_samples(ps_5p, TP == "D-01")
ps_5p_D01  <- prune_taxa(taxa_sums(ps_5p_D01) > 0, ps_5p_D01)

dist_5p_D01   <- distance(ps_5p_D01, method = "bray")
ord_5p_D01    <- ordinate(ps_5p_D01, method = "PCoA", distance = dist_5p_D01)
eig_5p_D01    <- ord_5p_D01$values$Relative_eig * 100
df_5p_D01     <- plot_ordination(ps_5p_D01, ord_5p_D01, justDF = TRUE)
meta_5p_D01   <- data.frame(sample_data(ps_5p_D01))
df_5p_D01$Treatmentcode <- factor(df_5p_D01$Treatmentcode,
                                  levels = c("Placebo", "Azithromycin"))

perm_5p_D01   <- adonis2(dist_5p_D01 ~ Treatmentcode,
                         data = meta_5p_D01, permutations = 999)
label_5p_D01  <- paste0("R\u00b2 = ", round(perm_5p_D01$R2[1], 4),
                        "\np = ",    round(perm_5p_D01$`Pr(>F)`[1], 3))

#---------- D-04 ----------
ps_5p_D04  <- subset_samples(ps_5p, TP == "D-04")
ps_5p_D04  <- prune_taxa(taxa_sums(ps_5p_D04) > 0, ps_5p_D04)

dist_5p_D04   <- distance(ps_5p_D04, method = "bray")
ord_5p_D04    <- ordinate(ps_5p_D04, method = "PCoA", distance = dist_5p_D04)
eig_5p_D04    <- ord_5p_D04$values$Relative_eig * 100
df_5p_D04     <- plot_ordination(ps_5p_D04, ord_5p_D04, justDF = TRUE)
meta_5p_D04   <- data.frame(sample_data(ps_5p_D04))
df_5p_D04$Treatmentcode <- factor(df_5p_D04$Treatmentcode,
                                  levels = c("Placebo", "Azithromycin"))

perm_5p_D04   <- adonis2(dist_5p_D04 ~ Treatmentcode,
                         data = meta_5p_D04, permutations = 999)
label_5p_D04  <- paste0("R\u00b2 = ", round(perm_5p_D04$R2[1], 4),
                        "\np = ",    round(perm_5p_D04$`Pr(>F)`[1], 3))

#---------- D-180 ----------
ps_5p_D180 <- subset_samples(ps_5p, TP == "D-180")
ps_5p_D180 <- prune_taxa(taxa_sums(ps_5p_D180) > 0, ps_5p_D180)

dist_5p_D180  <- distance(ps_5p_D180, method = "bray")
ord_5p_D180   <- ordinate(ps_5p_D180, method = "PCoA", distance = dist_5p_D180)
eig_5p_D180   <- ord_5p_D180$values$Relative_eig * 100
df_5p_D180    <- plot_ordination(ps_5p_D180, ord_5p_D180, justDF = TRUE)
meta_5p_D180  <- data.frame(sample_data(ps_5p_D180))
df_5p_D180$Treatmentcode <- factor(df_5p_D180$Treatmentcode,
                                   levels = c("Placebo", "Azithromycin"))

perm_5p_D180  <- adonis2(dist_5p_D180 ~ Treatmentcode,
                         data = meta_5p_D180, permutations = 999)
label_5p_D180 <- paste0("R\u00b2 = ", round(perm_5p_D180$R2[1], 4),
                        "\np = ",    round(perm_5p_D180$`Pr(>F)`[1], 3))

#---------- Plots — >=5 years ----------
plot_5p_D01 <- ggplot(df_5p_D01,
                      aes(Axis.1, Axis.2,
                          color = Treatmentcode,
                          fill  = Treatmentcode)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = label_5p_D01,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(name= NULL,values = trt_colors) +
  scale_fill_manual(name= NULL,values  = trt_colors) +
  coord_fixed() +
  labs(caption = "D-01",
       x     = paste0("PCoA1 (", round(eig_5p_D01[1], 1), "%)"),
       y     = paste0("PCoA2 (", round(eig_5p_D01[2], 1), "%)"),
       color = "Treatment", fill = "Treatment") +
  theme_bw(base_size = 12) +
  theme(plot.caption    = element_text(hjust = 0.5, face = "bold", size = 13,
                                       margin = margin(t = 8)),
        axis.title       = element_text(face = "bold", size = 11),
        panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
        panel.grid.minor = element_blank(),
        legend.position  = "none")

plot_5p_D04 <- ggplot(df_5p_D04,
                      aes(Axis.1, Axis.2,
                          color = Treatmentcode,
                          fill  = Treatmentcode)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = label_5p_D04,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(name= NULL,values = trt_colors) +
  scale_fill_manual(name= NULL,values  = trt_colors) +
  coord_fixed() +
  labs(caption  = "D-04",
       x     = paste0("PCoA1 (", round(eig_5p_D04[1], 1), "%)"),
       y     = paste0("PCoA2 (", round(eig_5p_D04[2], 1), "%)"),
       color = "Treatment", fill = "Treatment") +
  theme_bw(base_size = 12) +
  theme(plot.caption    = element_text(hjust = 0.5, face = "bold", size = 13,
                                       margin = margin(t = 8)),
        axis.title       = element_text(face = "bold", size = 11),
        panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
        panel.grid.minor = element_blank(),
        legend.position  = "none")

plot_5p_D180 <- ggplot(df_5p_D180,
                       aes(Axis.1, Axis.2,
                           color = Treatmentcode,
                           fill  = Treatmentcode)) +
  stat_ellipse(geom = "path", linetype = "dashed", linewidth = 0.8) +
  geom_point(shape = 21, size = 2.8, alpha = 0.88, stroke = 0.6) +
  annotate("text", x = Inf, y = Inf, label = label_5p_D180,
           hjust = 1.05, vjust = 1.3, fontface = "italic",
           size = 3.8, color = "grey10") +
  scale_color_manual(name= NULL,values = trt_colors) +
  scale_fill_manual(name= NULL,values  = trt_colors) +
  coord_fixed() +
  labs(caption = "D-180",
       x     = paste0("PCoA1 (", round(eig_5p_D180[1], 1), "%)"),
       y     = paste0("PCoA2 (", round(eig_5p_D180[2], 1), "%)"),
       color = "Treatment", fill = "Treatment") +
  theme_bw(base_size = 12) +
  theme(plot.caption    = element_text(hjust = 0.5, face = "bold", size = 13,
                                       margin = margin(t = 8)),
        axis.title       = element_text(face = "bold", size = 11),
        panel.grid.major = element_line(color = "grey92", linewidth = 0.35),
        panel.grid.minor = element_blank(),
        legend.position  = "none")

#---------- Combine — >=5 years ----------
fig_5p <- (plot_5p_D01 | plot_5p_D04 | plot_5p_D180) +
  plot_layout(guides = "collect") +
  plot_annotation(
    title = "Age Group: \u22655 Years",
    theme = theme(plot.title = element_text(hjust = 0.5, face = "bold", size = 15))
  ) &
  theme(legend.position  = "top",
        legend.direction = "horizontal",
        legend.title     = element_text(face = "bold", size = 12),
        legend.text      = element_text(size = 11),
        legend.key       = element_rect(fill = "white", color = NA))

fig_5p

ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/3.1.Beta_Div_Age/beta_trt_age5plus.png",
       plot = fig_5p, width = 13, height = 5.5, dpi = 600, bg = "white")



#-------------------------------------------------------------------------------------------------


