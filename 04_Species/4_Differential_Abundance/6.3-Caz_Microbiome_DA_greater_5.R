#------------------- Set Directory------------------------------------------------
setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater")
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

#--------------------------------------------------------------------------------------------


#-----------------------------------------------------------------------------

# ============================================================
# LEfSe Differential Abundance Pipeline — Age Group: >=5 years
# ============================================================

# [AG5] Load required libraries
library(microbiomeMarker)
library(ggplot2)
library(dplyr)
library(patchwork)

# [AG5] Set random seed for reproducibility
set.seed(123)

# [AG5] Load the full phyloseq object from disk
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

# ==========================================================
# [AG5] STEP 1: Subset phyloseq to Age Group >=5 years
# ==========================================================

# [AG5] Subset samples: keep only Type == "Unique" and age ">=5 years"


Phyloseq_sp_Uni_Age_5plus<-subset_samples(Physeq_Species,
               Type == "Unique" &
                 Age_Group ==  ">=5 years")

# [AG5] Define timepoints to loop over
timepoints_5plus <- c("D-01", "D-04", "D-180")

# [AG5] Initialize storage lists for LEfSe results
lefse_list_5plus   <- list()
marker_tables_5plus <- list()

# ==========================================================
# [AG5] STEP 2: Run LEfSe for each timepoint
# ==========================================================

# [AG5] Loop over each timepoint and run LEfSe analysis
for (tp in timepoints_5plus) {
  
  # [AG5] Subset samples to current timepoint
  ps_sub <- subset_samples(Phyloseq_sp_Uni_Age_5plus, TP == tp)
  
  # [AG5] Prune taxa with zero reads across all samples
  ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)
  
  # [AG5] Run LEfSe with CPM normalization, KW and Wilcoxon thresholds
  lefse_list_5plus[[tp]] <- run_lefse(
    ps              = ps_sub,
    norm            = "CPM",
    group           = "Treatmentcode",
    kw_cutoff       = 0.05,
    wilcoxon_cutoff = 0.05,
    lda_cutoff      = 1,
    taxa_rank       = "none"
  )
  
  # [AG5] Extract and store marker table for this timepoint
  marker_tables_5plus[[tp]] <- marker_table(lefse_list_5plus[[tp]])
}

# ==========================================================
# [AG5] STEP 3: Merge marker tables across timepoints
# ==========================================================

# [AG5] Extract individual timepoint marker tables
D01_5plus  <- marker_tables_5plus[["D-01"]]
D04_5plus  <- marker_tables_5plus[["D-04"]]
D180_5plus <- marker_tables_5plus[["D-180"]]

# [AG5] Annotate each table with its timepoint label
D01_5plus$Timepoint  <- "D-01"
D04_5plus$Timepoint  <- "D-04"
D180_5plus$Timepoint <- "D-180"

# [AG5] Merge all timepoints into one data frame and rename columns
merged_LEFSE_5plus <- rbind(D01_5plus, D04_5plus, D180_5plus) %>%
  rename(
    Differential_Taxa = feature,
    LDA_score         = ef_lda,
    Enrich_group      = enrich_group
  ) %>%
  # [AG5] Flip LDA score sign for Placebo group (negative direction)
  mutate(LDA_score = if_else(Enrich_group == "Placebo", -1 * LDA_score, LDA_score))

# [AG5] Preview merged result
head(merged_LEFSE_5plus)

# [AG5] Save merged results to CSV
write.csv(
  merged_LEFSE_5plus,
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/Merged_LEFSE_5plusyears.csv",
  row.names = FALSE
)

# [AG5] Reload merged CSV (optional checkpoint)
merged_LEFSE_5plus <- read.csv(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/Merged_LEFSE_5plusyears.csv",
  check.names = FALSE
)

# ==========================================================
# [AG5] STEP 4: Select Top 10 taxa per timepoint per group
# ==========================================================

# [AG5] Slice top 10 by absolute LDA score within each Timepoint x Enrich_group
Top10_LEFSE_5plus <- merged_LEFSE_5plus %>%
  group_by(Timepoint, Enrich_group) %>%
  slice_max(order_by = abs(LDA_score), n = 10) %>%
  ungroup()

# [AG5] Convert to plain data frame
Top10_LEFSE_5plus <- data.frame(Top10_LEFSE_5plus)

# [AG5] Save Top 10 results to CSV
write.csv(
  Top10_LEFSE_5plus,
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/Top10_LEFSE_5plusyears.csv",
  row.names = FALSE
)

# [AG5] Reload Top 10 CSV (optional checkpoint)
Top10_LEFSE_5plus <- read.csv(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/Top10_LEFSE_5plusyears.csv",
  check.names = FALSE
)

# ==========================================================
# [AG5] STEP 5: Split data by timepoint for plotting
# ==========================================================

# [AG5] Filter rows for Day 01
D01_plot_5plus  <- Top10_LEFSE_5plus %>% filter(Timepoint == "D-01")

# [AG5] Filter rows for Day 04
D04_plot_5plus  <- Top10_LEFSE_5plus %>% filter(Timepoint == "D-04")

# [AG5] Filter rows for Day 180
D180_plot_5plus <- Top10_LEFSE_5plus %>% filter(Timepoint == "D-180")

# ==========================================================
# [AG5] STEP 6: Build LEfSe plots — Day 01
# ==========================================================

# [AG5] Header annotation plot showing group direction for D01
header_plot_01_5plus <- ggplot() +
  # [AG5] Left label: Placebo direction
  annotate("text", x = -1.1, y = 0.5, label = "Placebo",
           fontface = "bold", size = 5) +
  # [AG5] Right label: Azithromycin direction
  annotate("text", x = 1.1, y = 0.5, label = "Azithromycin",
           fontface = "bold", size = 5) +
  # [AG5] Match x-axis range to main plot
  xlim(-2.0, 2.0) +
  ylim(0, 1) +
  # [AG5] Strip all theme elements
  theme_void()

# [AG5] Main bar plot for D01 filled by -log10(p-value)
main_plot_01_5plus <- ggplot(
  D01_plot_5plus,
  aes(x = reorder(Differential_Taxa, LDA_score),
      y = LDA_score,
      fill = -log10(pvalue))
) +
  # [AG5] Horizontal bar geometry with black border
  geom_col(width = 0.72, color = "black", linewidth = 0.3) +
  # [AG5] Flip coordinates so taxa names appear on y-axis
  coord_flip() +
  # [AG5] Color gradient: light orange (low) → dark red (high significance)
  scale_fill_gradient(low = "#FEE8C8", high = "#B30000",
                      name = expression(-log[10](p))) +
  # [AG5] Fix y-axis range and tick marks
  scale_y_continuous(
    limits = c(-2.65, 2.65),
    breaks = seq(-2, 2, 1),
    expand = expansion(mult = c(0.02, 0.02))
  ) +
  # [AG5] Axis labels
  labs(x = NULL, y = "LDA Score") +
  # [AG5] Classic theme base
  theme_classic(base_size = 15) +
  theme(
    # [AG5] Italic species names on y-axis
    axis.text.y  = element_text(face = "italic", size = 11),
    axis.text.x  = element_text(size = 11),
    axis.title.x = element_text(face = "bold", size = 15),
    legend.title = element_text(face = "bold"),
    # [AG5] Add border around plot panel
    panel.border = element_rect(color = "black", fill = NA, linewidth = 0.8)
  )

# [AG5] Stack header above main plot with patchwork
final_plot_01_5plus <- header_plot_01_5plus / main_plot_01_5plus +
  plot_layout(heights = c(0.7, 8))

# [AG5] Add overall title for D01 panel
Final_LEFSE_Plot_01_5plus <- final_plot_01_5plus +
  plot_annotation(
    title = "LEfSe Biomarkers at D01 — Age: \u22655 years",
    theme = theme(plot.title = element_text(
      hjust = 0.65, face = "bold", size = 20,
      margin = margin(b = 10)
    ))
  )

# [AG5] Display D01 plot
Final_LEFSE_Plot_01_5plus

# [AG5] Save D01 plot to PNG
ggsave(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/LEFSE_D01_5plusyears.png",
  plot     = Final_LEFSE_Plot_01_5plus,
  width    = 8, height = 8, dpi = 800
)

# ==========================================================
# [AG5] STEP 7: Build LEfSe plots — Day 04
# ==========================================================

# [AG5] Header annotation plot for D04
header_plot_04_5plus <- ggplot() +
  # [AG5] Placebo label (left/negative direction)
  annotate("text", x = -1.1, y = 0.5, label = "Placebo",
           fontface = "bold", size = 5) +
  # [AG5] Azithromycin label (right/positive direction)
  annotate("text", x = 1.1, y = 0.5, label = "Azithromycin",
           fontface = "bold", size = 5) +
  xlim(-2.0, 2.0) +
  ylim(0, 1) +
  theme_void()

# [AG5] Main bar plot for D04
main_plot_04_5plus <- ggplot(
  D04_plot_5plus,
  aes(x = reorder(Differential_Taxa, LDA_score),
      y = LDA_score,
      fill = -log10(pvalue))
) +
  # [AG5] Colored bars with border
  geom_col(width = 0.72, color = "black", linewidth = 0.3) +
  coord_flip() +
  # [AG5] Same color gradient for visual consistency across timepoints
  scale_fill_gradient(low = "#FEE8C8", high = "#B30000",
                      name = expression(-log[10](p))) +
  # [AG5] Slightly wider y-axis range for D04
  scale_y_continuous(
    limits = c(-3.0, 3.0),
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

# [AG5] Combine header and main for D04
final_plot_04_5plus <- header_plot_04_5plus / main_plot_04_5plus +
  plot_layout(heights = c(0.7, 8))

# [AG5] Add title to D04 combined plot
Final_LEFSE_Plot_04_5plus <- final_plot_04_5plus +
  plot_annotation(
    title = "LEfSe Biomarkers at D04 — Age: \u22655 years",
    theme = theme(plot.title = element_text(
      hjust = 0.5, face = "bold", size = 20,
      margin = margin(b = 10)
    ))
  )

# [AG5] Display D04 plot
Final_LEFSE_Plot_04_5plus

# [AG5] Save D04 plot to PNG
ggsave(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/LEFSE_D04_5plusyears.png",
  plot     = Final_LEFSE_Plot_04_5plus,
  width    = 8, height = 8, dpi = 800
)

# ==========================================================
# [AG5] STEP 8: Build LEfSe plots — Day 180
# ==========================================================

# [AG5] Header annotation plot for D180
header_plot_180_5plus <- ggplot() +
  annotate("text", x = -1.1, y = 0.5, label = "Placebo",
           fontface = "bold", size = 5) +
  annotate("text", x = 1.1, y = 0.5, label = "Azithromycin",
           fontface = "bold", size = 5) +
  xlim(-2.0, 2.0) +
  ylim(0, 1) +
  theme_void()

# [AG5] Main bar plot for D180
main_plot_180_5plus <- ggplot(
  D180_plot_5plus,
  aes(x = reorder(Differential_Taxa, LDA_score),
      y = LDA_score,
      fill = -log10(pvalue))
) +
  geom_col(width = 0.72, color = "black", linewidth = 0.3) +
  coord_flip() +
  scale_fill_gradient(low = "#FEE8C8", high = "#B30000",
                      name = expression(-log[10](p))) +
  scale_y_continuous(
    limits = c(-2.5, 2.55),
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

# [AG5] Combine header and main for D180
final_plot_180_5plus <- header_plot_180_5plus / main_plot_180_5plus +
  plot_layout(heights = c(0.7, 8))

# [AG5] Add title to D180 combined plot
Final_LEFSE_Plot_180_5plus <- final_plot_180_5plus +
  plot_annotation(
    title = "LEfSe Biomarkers at D180 — Age: \u22655 years",
    theme = theme(plot.title = element_text(
      hjust = 0.5, face = "bold", size = 20,
      margin = margin(b = 10)
    ))
  )

# [AG5] Display D180 plot
Final_LEFSE_Plot_180_5plus

# [AG5] Save D180 plot to PNG
ggsave(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/LEFSE_D180_5plusyears.png",
  plot     = Final_LEFSE_Plot_180_5plus,
  width    = 8, height = 8, dpi = 800
)

# ============================================================
# [AG5] END OF PIPELINE — Age Group: >=5 years
# ============================================================


