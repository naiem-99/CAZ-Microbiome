#------------------- Set Directory------------------------------------------------
setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/1-4_years")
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
#-------------------------- Done -----------------------------------------------------
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

#--------------------------------------- differential abundant taxa for age group ---------------------
# ============================================================
# LEfSe Differential Abundance Pipeline — Age Group: 1-4 years
# ============================================================

# [AG1] Load required libraries
library(microbiomeMarker)
library(ggplot2)
library(dplyr)
library(patchwork)
# [AG1] Set random seed for reproducibility
set.seed(123)
# [AG1] Load the full phyloseq object from disk
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")
# ==========================================================
# [AG1] STEP 1: Subset phyloseq to Age Group 1-4 years
# ==========================================================
# [AG1] Subset samples: keep only Type == "Unique" and age "1-4 years"
Phyloseq_sp_Uni_Age_1to4 <- subset_samples(Physeq_Species,
                                           Type  == "Unique" &
                                            Age_Group == "1-4 years")# [AG1] Define timepoints to loop over
timepoints_1to4 <- c("D-01", "D-04", "D-180")
# [AG1] Initialize storage lists for LEfSe results
lefse_list_1to4   <- list()
marker_tables_1to4 <- list()
# ==========================================================
# [AG1] STEP 2: Run LEfSe for each timepoint
# ==========================================================
# [AG1] Loop over each timepoint and run LEfSe analysis
for (tp in timepoints_1to4) {
  
  # [AG1] Subset samples to current timepoint
  ps_sub <- subset_samples(Phyloseq_sp_Uni_Age_1to4, TP == tp)
  
  # [AG1] Prune taxa with zero reads across all samples
  ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)
  
  # [AG1] Run LEfSe with CPM normalization, KW and Wilcoxon thresholds
  lefse_list_1to4[[tp]] <- run_lefse(
    ps             = ps_sub,
    norm           = "CPM",
    group          = "Treatmentcode",
    kw_cutoff      = 0.05,
    wilcoxon_cutoff = 0.05,
    lda_cutoff     = 1,
    taxa_rank      = "none"
  )
  
  # [AG1] Extract and store marker table for this timepoint
  marker_tables_1to4[[tp]] <- marker_table(lefse_list_1to4[[tp]])
}
# ==========================================================
# [AG1] STEP 3: Merge marker tables across timepoints
# ==========================================================
# [AG1] Extract individual timepoint marker tables
D01_1to4  <- marker_tables_1to4[["D-01"]]
D04_1to4  <- marker_tables_1to4[["D-04"]]
D180_1to4 <- marker_tables_1to4[["D-180"]]
# [AG1] Annotate each table with its timepoint label
D01_1to4$Timepoint  <- "D-01"
D04_1to4$Timepoint  <- "D-04"
D180_1to4$Timepoint <- "D-180"
# [AG1] Merge all timepoints into one data frame and rename columns
merged_LEFSE_1to4 <- rbind(D01_1to4, D04_1to4, D180_1to4) %>%
  rename(
    Differential_Taxa = feature,
    LDA_score         = ef_lda,
    Enrich_group      = enrich_group) %>%
  # [AG1] Flip LDA score sign for Placebo group (negative direction)
  mutate(LDA_score = if_else(Enrich_group == "Placebo", -1 * LDA_score, LDA_score))

# [AG1] Preview merged result
head(merged_LEFSE_1to4)

# [AG1] Save merged results to CSV
write.csv(merged_LEFSE_1to4,
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/1-4_years/Merged_LEFSE_1to4years.csv",row.names = FALSE)

# [AG1] Reload merged CSV (optional checkpoint)
merged_LEFSE_1to4 <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/1-4_years/Merged_LEFSE_1to4years.csv",check.names = FALSE)

# ==========================================================
# [AG1] STEP 4: Select Top 10 taxa per timepoint per group
# ==========================================================

# [AG1] Slice top 10 by absolute LDA score within each Timepoint x Enrich_group
Top10_LEFSE_1to4 <- merged_LEFSE_1to4 %>%group_by(Timepoint, Enrich_group) %>%slice_max(order_by = abs(LDA_score), n = 10) %>%ungroup()

# [AG1] Convert to plain data frame
Top10_LEFSE_1to4 <- data.frame(Top10_LEFSE_1to4)

# [AG1] Save Top 10 results to CSV
write.csv(Top10_LEFSE_1to4,"/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/1-4_years/Top10_LEFSE_1to4years.csv",row.names = FALSE)

# [AG1] Reload Top 10 CSV (optional checkpoint)
Top10_LEFSE_1to4 <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/1-4_years/Top10_LEFSE_1to4years.csv",check.names = FALSE)

# ==========================================================
# [AG1] STEP 5: Split data by timepoint for plotting
# ==========================================================

# [AG1] Filter rows for Day 01
D01_plot_1to4  <- Top10_LEFSE_1to4 %>% filter(Timepoint == "D-01")

# [AG1] Filter rows for Day 04
D04_plot_1to4  <- Top10_LEFSE_1to4 %>% filter(Timepoint == "D-04")

# [AG1] Filter rows for Day 180
D180_plot_1to4 <- Top10_LEFSE_1to4 %>% filter(Timepoint == "D-180")

# ==========================================================
# [AG1] STEP 6: Build LEfSe plots — Day 01
# ==========================================================

# [AG1] Header annotation plot showing group direction for D01
header_plot_01_1to4 <- ggplot() +
  # [AG1] Left label: Placebo direction
  annotate("text", x = -1.1, y = 0.5, label = "Placebo",
           fontface = "bold", size = 5) +
  # [AG1] Right label: Azithromycin direction
  annotate("text", x = 1.1, y = 0.5, label = "Azithromycin",
           fontface = "bold", size = 5) +
  # [AG1] Set axis limits to match main plot
  xlim(-2.0, 2.0) +
  ylim(0, 1) +
  # [AG1] Remove all non-data elements
  theme_void()

# [AG1] Main bar plot for D01 filled by -log10(p-value)
main_plot_01_1to4 <- ggplot(
  D01_plot_1to4,
  aes(x = reorder(Differential_Taxa, LDA_score),
      y = LDA_score,
      fill = -log10(pvalue))) +
  # [AG1] Horizontal bar geometry with black border
  geom_col(width = 0.72, color = "black", linewidth = 0.3) +
  # [AG1] Flip coordinates so taxa names appear on y-axis
  coord_flip() +
  # [AG1] Color gradient: light orange (low) → dark red (high significance)
  scale_fill_gradient(low = "#FEE8C8", high = "#B30000",
                      name = expression(-log[10](p))) +
  # [AG1] Fix y-axis range and breaks
  scale_y_continuous(
    limits = c(-2.55, 2.55),
    breaks = seq(-2, 2, 1),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  # [AG1] Axis labels
  labs(x = NULL, y = "LDA Score") +
  # [AG1] Classic theme base
  theme_classic(base_size = 15) +
  theme(
    # [AG1] Italic taxa names on y-axis
    axis.text.y  = element_text(face = "italic", size = 11),
    axis.text.x  = element_text(size = 11),
    axis.title.x = element_text(face = "bold", size = 15),
    legend.title = element_text(face = "bold"),
    # [AG1] Add border around plot panel
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

# [AG1] Stack header above main plot with patchwork
final_plot_01_1to4 <- header_plot_01_1to4 / main_plot_01_1to4 +
  plot_layout(heights = c(0.7, 8))

# [AG1] Add overall title for D01 panel
Final_LEFSE_Plot_01_1to4 <- final_plot_01_1to4 +
  plot_annotation(
    title = "LEfSe Biomarkers at D01 — Age: 1-4 years",
    theme = theme(plot.title = element_text(
      hjust = 0.65, face = "bold", size = 20,
      margin = margin(b = 10)
    ))
  )

# [AG1] Display D01 plot
Final_LEFSE_Plot_01_1to4

# [AG1] Save D01 plot to PNG
ggsave(filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/1-4_years/LEFSE_D01_1to4years.png",plot     = Final_LEFSE_Plot_01_1to4,width    = 8, height = 8, dpi = 800)

# ==========================================================
# [AG1] STEP 7: Build LEfSe plots — Day 04
# ==========================================================

# [AG1] Header annotation plot for D04
header_plot_04_1to4 <- ggplot() +
  # [AG1] Placebo label (left/negative direction)
  annotate("text", x = -1.1, y = 0.5, label = "Placebo",
           fontface = "bold", size = 5) +
  # [AG1] Azithromycin label (right/positive direction)
  annotate("text", x = 1.1, y = 0.5, label = "Azithromycin",
           fontface = "bold", size = 5) +
  xlim(-2.0, 2.0) +
  ylim(0, 1) +
  theme_void()

# [AG1] Main bar plot for D04
main_plot_04_1to4 <- ggplot(
  D04_plot_1to4,
  aes(x = reorder(Differential_Taxa, LDA_score),
      y = LDA_score,
      fill = -log10(pvalue))
) +
  # [AG1] Colored bars with border
  geom_col(width = 0.72, color = "black", linewidth = 0.3) +
  coord_flip() +
  # [AG1] Same color gradient as D01 for visual consistency
  scale_fill_gradient(low = "#FEE8C8", high = "#B30000",
                      name = expression(-log[10](p))) +
  # [AG1] Slightly wider range for D04
  scale_y_continuous(
    limits = c(-2.9, 3.05),
    breaks = seq(-2, 2, 1),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  labs(x = NULL, y = "LDA Score") +
  theme_classic(base_size = 15) +
  theme(
    axis.text.y  = element_text(face = "italic", size = 11),
    axis.text.x  = element_text(size = 11),
    axis.title.x = element_text(face = "bold", size = 15),
    legend.title = element_text(face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

# [AG1] Combine header and main for D04
final_plot_04_1to4 <- header_plot_04_1to4 / main_plot_04_1to4 +
  plot_layout(heights = c(0.7, 8))

# [AG1] Add title to D04 combined plot
Final_LEFSE_Plot_04_1to4 <- final_plot_04_1to4 +
  plot_annotation(
    title = "LEfSe Biomarkers at D04 — Age: 1-4 years",
    theme = theme(plot.title = element_text(
      hjust = 0.5, face = "bold", size = 20,
      margin = margin(b = 10))))

# [AG1] Display D04 plot
Final_LEFSE_Plot_04_1to4

# [AG1] Save D04 plot to PNG
ggsave(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/1-4_years/LEFSE_D04_1to4years.png",
  plot     = Final_LEFSE_Plot_04_1to4,
  width    = 8, height = 8, dpi = 800
)

# ==========================================================
# [AG1] STEP 8: Build LEfSe plots — Day 180
# ==========================================================

# [AG1] Header annotation plot for D180
header_plot_180_1to4 <- ggplot() +
  annotate("text", x = -1.1, y = 0.5, label = "Placebo",
           fontface = "bold", size = 5) +
  annotate("text", x = 1.1, y = 0.5, label = "Azithromycin",
           fontface = "bold", size = 5) +
  xlim(-2.0, 2.0) +
  ylim(0, 1) +
  theme_void()

# [AG1] Main bar plot for D180
main_plot_180_1to4 <- ggplot(
  D180_plot_1to4,
  aes(x = reorder(Differential_Taxa, LDA_score),
      y = LDA_score,
      fill = -log10(pvalue))
) +
  geom_col(width = 0.72, color = "black", linewidth = 0.3) +
  coord_flip() +
  scale_fill_gradient(low = "#FEE8C8", high = "#B30000",
                      name = expression(-log[10](p))) +
  scale_y_continuous(
    limits = c(-2.75, 2.6),
    breaks = seq(-2, 2, 1),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  labs(x = NULL, y = "LDA Score") +
  theme_classic(base_size = 15) +
  theme(
    axis.text.y  = element_text(face = "italic", size = 11),
    axis.text.x  = element_text(size = 11),
    axis.title.x = element_text(face = "bold", size = 15),
    legend.title = element_text(face = "bold"),
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

# [AG1] Combine header and main for D180
final_plot_180_1to4 <- header_plot_180_1to4 / main_plot_180_1to4 +
  plot_layout(heights = c(0.7, 8))

# [AG1] Add title to D180 combined plot
Final_LEFSE_Plot_180_1to4 <- final_plot_180_1to4 +
  plot_annotation(
    title = "LEfSe Biomarkers at D180 — Age: 1-4 years",
    theme = theme(plot.title = element_text(
      hjust = 0.5, face = "bold", size = 20,
      margin = margin(b = 10)
    ))
  )

# [AG1] Display D180 plot
Final_LEFSE_Plot_180_1to4
# [AG1] Save D180 plot to PNG
ggsave(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/1-4_years/LEFSE_D180_1to4years.png",
  plot     = Final_LEFSE_Plot_180_1to4,
  width    = 8, height = 8, dpi = 800)

# ============================================================
# [AG1] END OF PIPELINE — Age Group: 1-4 years
# ============================================================

#-------------------------------------------------------------------------------------------------
