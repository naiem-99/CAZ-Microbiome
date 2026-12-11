

setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater")
getwd()
#---------------------------------------------------------------------------------
#-----------------load packages----------------------------------------------------
#-----------------------------------------------------------------------------------


# ================================================================
# CLR-transformed heatmap — Top 40 species
# Age: >=5 years | D-01, D-04, D-180
# All three timepoints in one script
# ================================================================
library(phyloseq)
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(tibble)
library(vegan)
library(phyloseq)
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(tibble)
library(vegan)

rm(list = ls()); gc()
set.seed(123)

Physeq_Species <- readRDS(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

tx_colors <- c("Placebo"      = "#0072B2",
               "Azithromycin" = "#D55E00")


# ================================================================
# HEATMAP 1 — Age: >=5 years | D-01
# ================================================================

ps_sub_5plus_D01 <- subset_samples(Physeq_Species,
                                   Type      == "Unique" &
                                     Age_Group == ">=5 years" &
                                     TP        == "D-01")
ps_sub_5plus_D01 <- prune_taxa(taxa_sums(ps_sub_5plus_D01) > 0,
                               ps_sub_5plus_D01)

ps_ra_5plus_D01  <- transform_sample_counts(ps_sub_5plus_D01,
                                            function(x) x / sum(x))
top40_5plus_D01  <- names(sort(taxa_sums(ps_ra_5plus_D01),
                               decreasing = TRUE))[1:40]
ps_top_5plus_D01 <- prune_taxa(top40_5plus_D01, ps_sub_5plus_D01)

cat(sprintf(">=5 yr | D-01 — %d taxa | %d samples\n",
            ntaxa(ps_top_5plus_D01), nsamples(ps_top_5plus_D01)))

otu_raw_5plus_D01 <- as.data.frame(otu_table(ps_top_5plus_D01))
if (!taxa_are_rows(ps_top_5plus_D01)) otu_raw_5plus_D01 <- t(otu_raw_5plus_D01)

mat_clr_5plus_D01 <- t(decostand(t(otu_raw_5plus_D01 + 0.5),
                                 method = "clr", MARGIN = 1))

meta_5plus_D01 <- data.frame(sample_data(ps_top_5plus_D01),
                             stringsAsFactors = FALSE)
meta_5plus_D01 <- meta_5plus_D01[colnames(mat_clr_5plus_D01), , drop = FALSE]

n_plc <- sum(meta_5plus_D01$Treatmentcode == "Placebo")
n_azm <- sum(meta_5plus_D01$Treatmentcode == "Azithromycin")
title_5plus_D01 <- sprintf(
  "Top 40 Species (CLR-transformed) \u2014 Age: \u22655 years | Day 0",
  n_plc, n_azm)

clr_lim_5plus_D01 <- max(abs(quantile(as.vector(mat_clr_5plus_D01),
                                      c(0.02, 0.98))))
col_fun_5plus_D01 <- colorRamp2(
  c(-clr_lim_5plus_D01, 0, clr_lim_5plus_D01),
  c("#2166AC", "#F7F7F7", "#B2182B"))

top_annot_5plus_D01 <- HeatmapAnnotation(
  Treatment = meta_5plus_D01$Treatmentcode,
  col       = list(Treatment = tx_colors),
  annotation_name_side = "right",
  annotation_name_gp   = gpar(fontsize = 10, fontface = "bold"),
  simple_anno_size     = unit(5, "mm"),
  show_legend          = TRUE,
  show_annotation_name = TRUE,
  border               = FALSE)

hm_5plus_D01 <- Heatmap(
  matrix         = mat_clr_5plus_D01,
  col            = col_fun_5plus_D01,
  top_annotation = top_annot_5plus_D01,
  cluster_columns             = TRUE,
  clustering_method_columns   = "ward.D2",
  clustering_distance_columns = "euclidean",
  show_column_dend            = TRUE,
  column_dend_height          = unit(3, "cm"),
  show_column_names           = FALSE,
  cluster_rows                = TRUE,
  clustering_method_rows      = "ward.D2",
  clustering_distance_rows    = "euclidean",
  show_row_dend               = TRUE,
  row_dend_width              = unit(1.5, "cm"),
  row_names_side              = "right",
  row_names_gp                = gpar(fontsize = 8, fontface = "italic"),
  heatmap_legend_param = list(
    title         = "CLR score",
    at            = c(-clr_lim_5plus_D01, 0, clr_lim_5plus_D01),
    labels        = c(sprintf("%.1f", -clr_lim_5plus_D01),
                      "0",
                      sprintf("%.1f",  clr_lim_5plus_D01)),
    legend_height = unit(5, "cm"),
    direction     = "vertical",
    title_gp      = gpar(fontsize = 10, fontface = "bold"),
    labels_gp     = gpar(fontsize = 9),
    border        = FALSE),
  width   = unit(18, "cm"),
  height  = unit(22, "cm"),
  border  = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.3))

draw(hm_5plus_D01,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     merge_legend           = FALSE,
     column_title           = title_5plus_D01,
     column_title_gp        = gpar(fontsize = 13, fontface = "bold"),
     padding                = unit(c(8, 8, 10, 8), "mm"))

png(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/Heatmap_CLR_5plus_D01.png",
  width    = 6000, height = 5600, res = 400, bg = "white")
draw(hm_5plus_D01,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     merge_legend           = FALSE,
     column_title           = title_5plus_D01,
     column_title_gp        = gpar(fontsize = 13, fontface = "bold"),
     padding                = unit(c(8, 8, 10, 8), "mm"))
dev.off()
cat("Saved: Heatmap_CLR_5plus_D01.png\n")

# ================================================================
# HEATMAP 2 — Age: >=5 years | D-04
# ================================================================

ps_sub_5plus_D04 <- subset_samples(Physeq_Species,
                                   Type      == "Unique" &
                                     Age_Group == ">=5 years" &
                                     TP        == "D-04")
ps_sub_5plus_D04 <- prune_taxa(taxa_sums(ps_sub_5plus_D04) > 0,
                               ps_sub_5plus_D04)

ps_ra_5plus_D04  <- transform_sample_counts(ps_sub_5plus_D04,
                                            function(x) x / sum(x))
top40_5plus_D04  <- names(sort(taxa_sums(ps_ra_5plus_D04),
                               decreasing = TRUE))[1:40]
ps_top_5plus_D04 <- prune_taxa(top40_5plus_D04, ps_sub_5plus_D04)

cat(sprintf(">=5 yr | D-04 — %d taxa | %d samples\n",
            ntaxa(ps_top_5plus_D04), nsamples(ps_top_5plus_D04)))

otu_raw_5plus_D04 <- as.data.frame(otu_table(ps_top_5plus_D04))
if (!taxa_are_rows(ps_top_5plus_D04)) otu_raw_5plus_D04 <- t(otu_raw_5plus_D04)

mat_clr_5plus_D04 <- t(decostand(t(otu_raw_5plus_D04 + 0.5),
                                 method = "clr", MARGIN = 1))

meta_5plus_D04 <- data.frame(sample_data(ps_top_5plus_D04),
                             stringsAsFactors = FALSE)
meta_5plus_D04 <- meta_5plus_D04[colnames(mat_clr_5plus_D04), , drop = FALSE]

n_plc <- sum(meta_5plus_D04$Treatmentcode == "Placebo")
n_azm <- sum(meta_5plus_D04$Treatmentcode == "Azithromycin")
title_5plus_D04 <- sprintf(
  "Top 40 Species (CLR-transformed) \u2014 Age: \u22655 years | Day 4",
  n_plc, n_azm)

clr_lim_5plus_D04 <- max(abs(quantile(as.vector(mat_clr_5plus_D04),
                                      c(0.02, 0.98))))
col_fun_5plus_D04 <- colorRamp2(
  c(-clr_lim_5plus_D04, 0, clr_lim_5plus_D04),
  c("#2166AC", "#F7F7F7", "#B2182B"))

top_annot_5plus_D04 <- HeatmapAnnotation(
  Treatment = meta_5plus_D04$Treatmentcode,
  col       = list(Treatment = tx_colors),
  annotation_name_side = "right",
  annotation_name_gp   = gpar(fontsize = 10, fontface = "bold"),
  simple_anno_size     = unit(5, "mm"),
  show_legend          = TRUE,
  show_annotation_name = TRUE,
  border               = FALSE)

hm_5plus_D04 <- Heatmap(
  matrix         = mat_clr_5plus_D04,
  col            = col_fun_5plus_D04,
  top_annotation = top_annot_5plus_D04,
  cluster_columns             = TRUE,
  clustering_method_columns   = "ward.D2",
  clustering_distance_columns = "euclidean",
  show_column_dend            = TRUE,
  column_dend_height          = unit(3, "cm"),
  show_column_names           = FALSE,
  cluster_rows                = TRUE,
  clustering_method_rows      = "ward.D2",
  clustering_distance_rows    = "euclidean",
  show_row_dend               = TRUE,
  row_dend_width              = unit(1.5, "cm"),
  row_names_side              = "right",
  row_names_gp                = gpar(fontsize = 8, fontface = "italic"),
  heatmap_legend_param = list(
    title         = "CLR score",
    at            = c(-clr_lim_5plus_D04, 0, clr_lim_5plus_D04),
    labels        = c(sprintf("%.1f", -clr_lim_5plus_D04),
                      "0",
                      sprintf("%.1f",  clr_lim_5plus_D04)),
    legend_height = unit(5, "cm"),
    direction     = "vertical",
    title_gp      = gpar(fontsize = 10, fontface = "bold"),
    labels_gp     = gpar(fontsize = 9),
    border        = FALSE),
  width   = unit(18, "cm"),
  height  = unit(22, "cm"),
  border  = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.3))

draw(hm_5plus_D04,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     merge_legend           = FALSE,
     column_title           = title_5plus_D04,
     column_title_gp        = gpar(fontsize = 13, fontface = "bold"),
     padding                = unit(c(8, 8, 10, 8), "mm"))

png(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/Heatmap_CLR_5plus_D04.png",
  width    = 6000, height = 5600, res = 400, bg = "white")
draw(hm_5plus_D04,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     merge_legend           = FALSE,
     column_title           = title_5plus_D04,
     column_title_gp        = gpar(fontsize = 13, fontface = "bold"),
     padding                = unit(c(8, 8, 10, 8), "mm"))
dev.off()
cat("Saved: Heatmap_CLR_5plus_D04.png\n")

# ================================================================
# HEATMAP 3 — Age: >=5 years | D-180
# ================================================================

ps_sub_5plus_D180 <- subset_samples(Physeq_Species,
                                    Type      == "Unique" &
                                      Age_Group == ">=5 years" &
                                      TP        == "D-180")
ps_sub_5plus_D180 <- prune_taxa(taxa_sums(ps_sub_5plus_D180) > 0,
                                ps_sub_5plus_D180)

ps_ra_5plus_D180  <- transform_sample_counts(ps_sub_5plus_D180,
                                             function(x) x / sum(x))
top40_5plus_D180  <- names(sort(taxa_sums(ps_ra_5plus_D180),
                                decreasing = TRUE))[1:40]
ps_top_5plus_D180 <- prune_taxa(top40_5plus_D180, ps_sub_5plus_D180)

cat(sprintf(">=5 yr | D-180 — %d taxa | %d samples\n",
            ntaxa(ps_top_5plus_D180), nsamples(ps_top_5plus_D180)))

otu_raw_5plus_D180 <- as.data.frame(otu_table(ps_top_5plus_D180))
if (!taxa_are_rows(ps_top_5plus_D180)) otu_raw_5plus_D180 <- t(otu_raw_5plus_D180)

mat_clr_5plus_D180 <- t(decostand(t(otu_raw_5plus_D180 + 0.5),
                                  method = "clr", MARGIN = 1))

meta_5plus_D180 <- data.frame(sample_data(ps_top_5plus_D180),
                              stringsAsFactors = FALSE)
meta_5plus_D180 <- meta_5plus_D180[colnames(mat_clr_5plus_D180), , drop = FALSE]

n_plc <- sum(meta_5plus_D180$Treatmentcode == "Placebo")
n_azm <- sum(meta_5plus_D180$Treatmentcode == "Azithromycin")
title_5plus_D180 <- sprintf(
  "Top 40 Species (CLR-transformed) \u2014 Age: \u22655 years | Day 180",
  n_plc, n_azm)

clr_lim_5plus_D180 <- max(abs(quantile(as.vector(mat_clr_5plus_D180),
                                       c(0.02, 0.98))))
col_fun_5plus_D180 <- colorRamp2(
  c(-clr_lim_5plus_D180, 0, clr_lim_5plus_D180),
  c("#2166AC", "#F7F7F7", "#B2182B"))

top_annot_5plus_D180 <- HeatmapAnnotation(
  Treatment = meta_5plus_D180$Treatmentcode,
  col       = list(Treatment = tx_colors),
  annotation_name_side = "right",
  annotation_name_gp   = gpar(fontsize = 10, fontface = "bold"),
  simple_anno_size     = unit(5, "mm"),
  show_legend          = TRUE,
  show_annotation_name = TRUE,
  border               = FALSE)

hm_5plus_D180 <- Heatmap(
  matrix         = mat_clr_5plus_D180,
  col            = col_fun_5plus_D180,
  top_annotation = top_annot_5plus_D180,
  cluster_columns             = TRUE,
  clustering_method_columns   = "ward.D2",
  clustering_distance_columns = "euclidean",
  show_column_dend            = TRUE,
  column_dend_height          = unit(3, "cm"),
  show_column_names           = FALSE,
  cluster_rows                = TRUE,
  clustering_method_rows      = "ward.D2",
  clustering_distance_rows    = "euclidean",
  show_row_dend               = TRUE,
  row_dend_width              = unit(1.5, "cm"),
  row_names_side              = "right",
  row_names_gp                = gpar(fontsize = 8, fontface = "italic"),
  heatmap_legend_param = list(
    title         = "CLR score",
    at            = c(-clr_lim_5plus_D180, 0, clr_lim_5plus_D180),
    labels        = c(sprintf("%.1f", -clr_lim_5plus_D180),
                      "0",
                      sprintf("%.1f",  clr_lim_5plus_D180)),
    legend_height = unit(5, "cm"),
    direction     = "vertical",
    title_gp      = gpar(fontsize = 10, fontface = "bold"),
    labels_gp     = gpar(fontsize = 9),
    border        = FALSE),
  width   = unit(18, "cm"),
  height  = unit(22, "cm"),
  border  = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.3))

draw(hm_5plus_D180,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     merge_legend           = FALSE,
     column_title           = title_5plus_D180,
     column_title_gp        = gpar(fontsize = 13, fontface = "bold"),
     padding                = unit(c(8, 8, 10, 8), "mm"))

png(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/Heatmap_CLR_5plus_D180.png",
  width    = 6000, height = 5600, res = 400, bg = "white")
draw(hm_5plus_D180,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     merge_legend           = FALSE,
     column_title           = title_5plus_D180,
     column_title_gp        = gpar(fontsize = 13, fontface = "bold"),
     padding                = unit(c(8, 8, 10, 8), "mm"))
dev.off()
cat("Saved: Heatmap_CLR_5plus_D180.png\n")

cat("\nAll 3 heatmaps saved to Age_Group_Most_Abundence_Heatmap/\n")