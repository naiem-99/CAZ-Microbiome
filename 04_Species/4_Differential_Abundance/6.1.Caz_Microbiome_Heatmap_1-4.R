#------------------- Set Directory------------------------------------------------
setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/1-4_years")
getwd()
#---------------------------------------------------------------------------------

#--------------------------Heatmap of all (relative abundence) daypoint azm enriched species ---------------------------------------------------------------
# ==========================================================
# [HM_1to4_AZM] Heatmap — AZM-enriched taxa, Age 1–4 years
# Adapted from HM_OV_AZM template
# ==========================================================
#----------------------------------------------------------------
#Metagenomics: Principle, Types, Steps, Uses, Examples, Diagram

# ================================================================
# CLR-transformed heatmap — Top 40 species
# Age: 1-4 years | D-01
# Single dendrogram across ALL samples
# Treatment shown as colour bar annotation at top
# Colour scale: ssGSEA style — red(high) → white → blue(low)
# ================================================================

library(phyloseq)
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(tibble)
library(vegan)
#------------------------------D01---------------------------------
rm(list = ls()); gc()
set.seed(123)

Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

tx_colors <- c("Placebo"      = "#00CDCD",   "Azithromycin" = "#FF3E96")
# ── STEP 1: Subset ──────────────────────────────────────────────
ps_sub <- subset_samples(Physeq_Species,Type == "Unique" & Age_Group == "1-4 years" & TP == "D-01")
ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)

# ── STEP 2: Top 40 by mean relative abundance ───────────────────
ps_ra  <- transform_sample_counts(ps_sub, function(x) x / sum(x))

top40  <- names(sort(taxa_sums(ps_ra), decreasing = TRUE))[1:40]
ps_top <- prune_taxa(top40, ps_sub)

# ── STEP 3: CLR transform ───────────────────────────────────────
otu_raw <- as.data.frame(otu_table(ps_top))
if (!taxa_are_rows(ps_top)) otu_raw <- t(otu_raw)

mat_clr <- t(decostand(t(otu_raw + 0.5), method = "clr", MARGIN = 1))

# ── STEP 4: Metadata ────────────────────────────────────────────
meta <- data.frame(sample_data(ps_top), stringsAsFactors = FALSE)
meta <- meta[colnames(mat_clr), , drop = FALSE]

# ── STEP 5: Colour scale — ssGSEA style ─────────────────────────
# red (high CLR) → white (mean) → blue (low CLR)
clr_lim <- max(abs(quantile(as.vector(mat_clr), c(0.02, 0.98))))

col_fun <- colorRamp2(
  c(-clr_lim, 0, clr_lim),
  c("#2166AC",   # deep blue  — low CLR (below species mean)
    "#F7F7F7",   # white      — at mean (0)
    "#B2182B"))  # deep red   — high CLR (above species mean)

cat(sprintf("CLR scale: -%.2f  to  +%.2f\n", clr_lim, clr_lim))

# ── STEP 6: Top annotation — Treatment bar ──────────────────────
top_annot <- HeatmapAnnotation(
  Treatment = meta$Treatmentcode,
  col       = list(Treatment = tx_colors),
  annotation_name_side = "right",
  annotation_name_gp   = gpar(fontsize = 10, fontface = "bold"),
  simple_anno_size     = unit(5, "mm"),
  show_legend          = TRUE,
  show_annotation_name = TRUE,
  border               = FALSE)

# ── STEP 7: Build heatmap ───────────────────────────────────────
hm <- Heatmap(
  matrix         = mat_clr,
  col            = col_fun,
  top_annotation = top_annot,
  
  # ── Single dendrogram across ALL samples ──────────────
  cluster_columns             = TRUE,
  clustering_method_columns   = "ward.D2",
  clustering_distance_columns = "euclidean",
  show_column_dend            = TRUE,
  column_dend_height          = unit(3, "cm"),
  show_column_names           = FALSE,
  
  # ── Row (species) clustering ───────────────────────────
  cluster_rows                = TRUE,
  clustering_method_rows      = "ward.D2",
  clustering_distance_rows    = "euclidean",
  show_row_dend               = TRUE,
  row_dend_width              = unit(1.5, "cm"),
  row_names_side              = "right",
  row_names_gp                = gpar(fontsize = 8, fontface = "italic"),
  
  # ── Legend — ssGSEA style: -4  0  4 ──────────────────
  heatmap_legend_param = list(
    title         = "CLR score",
    at            = c(-clr_lim, 0, clr_lim),
    labels        = c(sprintf("-%.0f", clr_lim),
                      "0",
                      sprintf("%.0f",  clr_lim)),
    legend_height = unit(4, "cm"),
    direction     = "vertical",
    title_gp      = gpar(fontsize = 10, fontface = "bold"),
    labels_gp     = gpar(fontsize = 9),
    border        = FALSE),
  
  # ── Dimensions ────────────────────────────────────────
  width   = unit(18, "cm"),
  height  = unit(22, "cm"),
  border  = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.3))

# ── STEP 8: Screen preview ──────────────────────────────────────
draw(hm,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     merge_legend           = FALSE,
     column_title    = "Top 40 Species (CLR-transformed) \u2014 Age: 1\u20134 years | Day 0",
     column_title_gp = gpar(fontsize = 13, fontface = "bold"),
     padding         = unit(c(8, 8, 10, 8), "mm"))

# ── STEP 9: Save PNG ────────────────────────────────────────────


png(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/1-4_years/Heatmap_CLR_1to4yr_D01.png",
  width    = 4800,
  height   = 5200,
  res      = 400,
  bg       = "white")

draw(hm,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     merge_legend           = FALSE,
     column_title    = "Top 40 Species (CLR-transformed) \u2014 Age: 1\u20134 years | Day 0",
     column_title_gp = gpar(fontsize = 13, fontface = "bold"),
     padding         = unit(c(8, 8, 10, 8), "mm"))

dev.off()
cat("Saved: Heatmap_CLR_1to4yr_D01.png\n")

#---------------------------------------------------------------------------------------------------------


# ================================================================
# CLR-transformed heatmap — Top 40 species
# Age: 1-4 years | D-04
# Single dendrogram across ALL samples
# Treatment shown as colour bar annotation at top
# Colour scale: ssGSEA style — red(high) → white → blue(low)
# ================================================================

library(phyloseq)
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(tibble)
library(vegan)

dev.off()
rm(list = ls()); gc()
set.seed(123)

Physeq_Species <- readRDS(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

tx_colors <- c("Placebo"      = "#00CDCD",
               "Azithromycin" = "#FF3E96")

# ── STEP 1: Subset — 1-4 years | D-04 ──────────────────────────
ps_sub_1_4_D04 <- subset_samples(Physeq_Species,
                                 Type      == "Unique" &
                                   Age_Group == "1-4 years" &
                                   TP        == "D-04")          # ← D-04
ps_sub_1_4_D04 <- prune_taxa(taxa_sums(ps_sub_1_4_D04) > 0,
                             ps_sub_1_4_D04)

# ── STEP 2: Top 40 by mean relative abundance ───────────────────
ps_ra_1_4_D04  <- transform_sample_counts(ps_sub_1_4_D04,
                                          function(x) x / sum(x))
top40_1_4_D04  <- names(sort(taxa_sums(ps_ra_1_4_D04),decreasing = TRUE))[1:40]

ps_top_1_4_D04 <- prune_taxa(top40_1_4_D04, ps_sub_1_4_D04)

cat(sprintf("1-4 yr | D-04 — %d taxa | %d samples\n",
            ntaxa(ps_top_1_4_D04),
            nsamples(ps_top_1_4_D04)))

# ── STEP 3: CLR transform ───────────────────────────────────────
otu_raw_1_4_D04 <- as.data.frame(otu_table(ps_top_1_4_D04))
if (!taxa_are_rows(ps_top_1_4_D04)) otu_raw_1_4_D04 <- t(otu_raw_1_4_D04)

mat_clr_1_4_D04 <- t(decostand(t(otu_raw_1_4_D04 + 0.5),
                               method = "clr",
                               MARGIN = 1))

# ── STEP 4: Metadata ────────────────────────────────────────────
meta_1_4_D04 <- data.frame(sample_data(ps_top_1_4_D04),
                           stringsAsFactors = FALSE)
meta_1_4_D04 <- meta_1_4_D04[colnames(mat_clr_1_4_D04), , drop = FALSE]

# ── STEP 5: Colour scale ────────────────────────────────────────
clr_lim_1_4_D04 <- max(abs(quantile(as.vector(mat_clr_1_4_D04),
                                    c(0.02, 0.98))))

col_fun_1_4_D04 <- colorRamp2(
  c(-clr_lim_1_4_D04, 0, clr_lim_1_4_D04),
  c("#2166AC",   # deep blue — low CLR
    "#F7F7F7",   # white     — at mean
    "#B2182B"))  # deep red  — high CLR

cat(sprintf("CLR scale: -%.2f  to  +%.2f\n",
            clr_lim_1_4_D04, clr_lim_1_4_D04))

# ── STEP 6: Top annotation ──────────────────────────────────────
top_annot_1_4_D04 <- HeatmapAnnotation(
  Treatment = meta_1_4_D04$Treatmentcode,
  col       = list(Treatment = tx_colors),
  annotation_name_side = "right",
  annotation_name_gp   = gpar(fontsize = 10, fontface = "bold"),
  simple_anno_size     = unit(5, "mm"),
  show_legend          = TRUE,
  show_annotation_name = TRUE,
  border               = FALSE)

# ── STEP 7: Build heatmap ───────────────────────────────────────
hm_1_4_D04 <- Heatmap(
  matrix         = mat_clr_1_4_D04,
  col            = col_fun_1_4_D04,
  top_annotation = top_annot_1_4_D04,
  
  # ── Single dendrogram across ALL samples ──────────────
  cluster_columns             = TRUE,
  clustering_method_columns   = "ward.D2",
  clustering_distance_columns = "euclidean",
  show_column_dend            = TRUE,
  column_dend_height          = unit(3, "cm"),
  show_column_names           = FALSE,
  
  # ── Row (species) clustering ───────────────────────────
  cluster_rows                = TRUE,
  clustering_method_rows      = "ward.D2",
  clustering_distance_rows    = "euclidean",
  show_row_dend               = TRUE,
  row_dend_width              = unit(1.5, "cm"),
  row_names_side              = "right",
  row_names_gp                = gpar(fontsize = 8, fontface = "italic"),
  
  # ── Legend ────────────────────────────────────────────
  heatmap_legend_param = list(
    title         = "CLR score",
    at            = c(-clr_lim_1_4_D04, 0, clr_lim_1_4_D04),
    labels        = c(sprintf("-%.0f", clr_lim_1_4_D04),
                      "0",
                      sprintf("%.0f",  clr_lim_1_4_D04)),
    legend_height = unit(4, "cm"),
    direction     = "vertical",
    title_gp      = gpar(fontsize = 10, fontface = "bold"),
    labels_gp     = gpar(fontsize = 9),
    border        = FALSE),
  
  # ── Dimensions ────────────────────────────────────────
  width   = unit(18, "cm"),
  height  = unit(22, "cm"),
  border  = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.3))

# ── STEP 8: Screen preview ──────────────────────────────────────
draw(hm_1_4_D04,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     merge_legend           = FALSE,
     column_title    = "Top 40 Species (CLR-transformed) \u2014 Age: 1\u20134 years | Day 4",
     column_title_gp = gpar(fontsize = 13, fontface = "bold"),
     padding         = unit(c(8, 8, 10, 8), "mm"))

# ── STEP 9: Save PNG ────────────────────────────────────────────


png(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/1-4_years/Heatmap_CLR_1_4_D04.png",
  width    = 4800,
  height   = 5200,
  res      = 400,
  bg       = "white")

draw(hm_1_4_D04,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     merge_legend           = FALSE,
     column_title    = "Top 40 Species (CLR-transformed) \u2014 Age: 1\u20134 years | Day 4",
     column_title_gp = gpar(fontsize = 13, fontface = "bold"),
     padding         = unit(c(8, 8, 10, 8), "mm"))

dev.off()


#----------------------------------
# ================================================================
# CLR-transformed heatmap — Top 40 species
# Age: 1-4 years | D-180
# Single dendrogram across ALL samples
# Treatment shown as colour bar annotation at top
# Colour scale: ssGSEA style — red(high) → white → blue(low)
# ================================================================

library(phyloseq)
library(ComplexHeatmap)
library(circlize)
library(dplyr)
library(tibble)
library(vegan)

dev.off()
rm(list = ls()); gc()
set.seed(123)

Physeq_Species <- readRDS(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

tx_colors <- c("Placebo"      = "#00CDCD",
               "Azithromycin" = "#FF3E96")

# ── STEP 1: Subset — 1-4 years | D-180 ─────────────────────────
ps_sub_1_4_D180 <- subset_samples(Physeq_Species,
                                  Type      == "Unique" &
                                    Age_Group == "1-4 years" &
                                    TP        == "D-180")        # ← D-180
ps_sub_1_4_D180 <- prune_taxa(taxa_sums(ps_sub_1_4_D180) > 0,
                              ps_sub_1_4_D180)

# ── STEP 2: Top 40 by mean relative abundance ───────────────────
ps_ra_1_4_D180  <- transform_sample_counts(ps_sub_1_4_D180,
                                           function(x) x / sum(x))
top40_1_4_D180  <- names(sort(taxa_sums(ps_ra_1_4_D180),
                              decreasing = TRUE))[1:40]
ps_top_1_4_D180 <- prune_taxa(top40_1_4_D180, ps_sub_1_4_D180)

cat(sprintf("1-4 yr | D-180 — %d taxa | %d samples\n",
            ntaxa(ps_top_1_4_D180),
            nsamples(ps_top_1_4_D180)))

# ── STEP 3: CLR transform ───────────────────────────────────────
otu_raw_1_4_D180 <- as.data.frame(otu_table(ps_top_1_4_D180))
if (!taxa_are_rows(ps_top_1_4_D180)) otu_raw_1_4_D180 <- t(otu_raw_1_4_D180)

mat_clr_1_4_D180 <- t(decostand(t(otu_raw_1_4_D180 + 0.5),
                                method = "clr",
                                MARGIN = 1))

# ── STEP 4: Metadata ────────────────────────────────────────────
meta_1_4_D180 <- data.frame(sample_data(ps_top_1_4_D180),stringsAsFactors = FALSE)

meta_1_4_D180 <- meta_1_4_D180[colnames(mat_clr_1_4_D180), , drop = FALSE]

# ── STEP 5: Colour scale ────────────────────────────────────────
clr_lim_1_4_D180 <- max(abs(quantile(as.vector(mat_clr_1_4_D180),
                                     c(0.02, 0.98))))

col_fun_1_4_D180 <- colorRamp2(
  c(-clr_lim_1_4_D180, 0, clr_lim_1_4_D180),
  c("#2166AC",   # deep blue — low CLR
    "#F7F7F7",   # white     — at mean
    "#B2182B"))  # deep red  — high CLR

cat(sprintf("CLR scale: -%.2f  to  +%.2f\n",
            clr_lim_1_4_D180, clr_lim_1_4_D180))

# ── STEP 6: Top annotation ──────────────────────────────────────
top_annot_1_4_D180 <- HeatmapAnnotation(
  Treatment = meta_1_4_D180$Treatmentcode,
  col       = list(Treatment = tx_colors),
  annotation_name_side = "right",
  annotation_name_gp   = gpar(fontsize = 10, fontface = "bold"),
  simple_anno_size     = unit(5, "mm"),
  show_legend          = TRUE,
  show_annotation_name = TRUE,
  border               = FALSE)

# ── STEP 7: Build heatmap ───────────────────────────────────────
hm_1_4_D180 <- Heatmap(
  matrix         = mat_clr_1_4_D180,
  col            = col_fun_1_4_D180,
  top_annotation = top_annot_1_4_D180,
  
  # ── Single dendrogram across ALL samples ──────────────
  cluster_columns             = TRUE,
  clustering_method_columns   = "ward.D2",
  clustering_distance_columns = "euclidean",
  show_column_dend            = TRUE,
  column_dend_height          = unit(3, "cm"),
  show_column_names           = FALSE,
  
  # ── Row (species) clustering ───────────────────────────
  cluster_rows                = TRUE,
  clustering_method_rows      = "ward.D2",
  clustering_distance_rows    = "euclidean",
  show_row_dend               = TRUE,
  row_dend_width              = unit(1.5, "cm"),
  row_names_side              = "right",
  row_names_gp                = gpar(fontsize = 8, fontface = "italic"),
  
  # ── Legend ────────────────────────────────────────────
  heatmap_legend_param = list(
    title         = "CLR score",
    at            = c(-clr_lim_1_4_D180, 0, clr_lim_1_4_D180),
    labels        = c(sprintf("-%.0f", clr_lim_1_4_D180),
                      "0",
                      sprintf("%.0f",  clr_lim_1_4_D180)),
    legend_height = unit(4, "cm"),
    direction     = "vertical",
    title_gp      = gpar(fontsize = 10, fontface = "bold"),
    labels_gp     = gpar(fontsize = 9),
    border        = FALSE),
  
  # ── Dimensions ────────────────────────────────────────
  width   = unit(18, "cm"),
  height  = unit(22, "cm"),
  border  = TRUE,
  rect_gp = gpar(col = "white", lwd = 0.3))

# ── STEP 8: Screen preview ──────────────────────────────────────
draw(hm_1_4_D180,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     merge_legend           = FALSE,
     column_title    = "Top 40 Species (CLR-transformed) \u2014 Age: 1\u20134 years | Day 180",
     column_title_gp = gpar(fontsize = 13, fontface = "bold"),
     padding         = unit(c(8, 8, 10, 8), "mm"))

# ── STEP 9: Save PNG ────────────────────────────────────────────


png(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/1-4_years/Heatmap_CLR_1_4_D180.png",
  width    = 4800,
  height   = 5200,
  res      = 400,
  bg       = "white")

draw(hm_1_4_D180,
     heatmap_legend_side    = "right",
     annotation_legend_side = "right",
     merge_legend           = FALSE,
     column_title    = "Top 40 Species (CLR-transformed) \u2014 Age: 1\u20134 years | Day 180",
     column_title_gp = gpar(fontsize = 13, fontface = "bold"),
     padding         = unit(c(8, 8, 10, 8), "mm"))

dev.off()
#--------------------------------------------------------------------------------------------------------



