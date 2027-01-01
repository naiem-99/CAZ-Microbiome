# ── LEfSe differential abundance: age >=5 years ───────────────────────────────

# ── Working directory ─────────────────────────────────────────────────────────

setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater")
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
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

# ── Data ──────────────────────────────────────────────────────────────────────

library(microbiomeMarker)
library(ggplot2)
library(dplyr)
library(patchwork)

set.seed(123)

Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")

# ── Step 1: Subset to age >=5 years ───────────────────────────────────────────

# Unique samples only

Phyloseq_sp_Uni_Age_5plus <- subset_samples(Physeq_Species,
               Type == "Unique" &
                 Age_Group ==  ">=5 years")

timepoints_5plus <- c("D-01", "D-04", "D-180")

lefse_list_5plus   <- list()
marker_tables_5plus <- list()

# ── Step 2: Run LEfSe for each timepoint ──────────────────────────────────────

for (tp in timepoints_5plus) {

  ps_sub <- subset_samples(Phyloseq_sp_Uni_Age_5plus, TP == tp)

  ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)

  # CPM normalization with Kruskal-Wallis and Wilcoxon cutoffs
  lefse_list_5plus[[tp]] <- run_lefse(
    ps              = ps_sub,
    norm            = "CPM",
    group           = "Treatmentcode",
    kw_cutoff       = 0.05,
    wilcoxon_cutoff = 0.05,
    lda_cutoff      = 1,
    taxa_rank       = "none"
  )

  marker_tables_5plus[[tp]] <- marker_table(lefse_list_5plus[[tp]])
}

# ── Step 3: Merge the marker tables ───────────────────────────────────────────

D01_5plus  <- marker_tables_5plus[["D-01"]]
D04_5plus  <- marker_tables_5plus[["D-04"]]
D180_5plus <- marker_tables_5plus[["D-180"]]

D01_5plus$Timepoint  <- "D-01"
D04_5plus$Timepoint  <- "D-04"
D180_5plus$Timepoint <- "D-180"

# Merge all timepoints and rename the columns
merged_LEFSE_5plus <- rbind(D01_5plus, D04_5plus, D180_5plus) %>%
  rename(
    Differential_Taxa = feature,
    LDA_score         = ef_lda,
    Enrich_group      = enrich_group
  ) %>%
  # Placebo scores are flipped to negative so that bars point left
  mutate(LDA_score = if_else(Enrich_group == "Placebo", -1 * LDA_score, LDA_score))

head(merged_LEFSE_5plus)

write.csv(
  merged_LEFSE_5plus,
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/Merged_LEFSE_5plusyears.csv",
  row.names = FALSE
)

merged_LEFSE_5plus <- read.csv(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/Merged_LEFSE_5plusyears.csv",
  check.names = FALSE
)

# ── Step 4: Top 10 taxa per timepoint and group ───────────────────────────────

# Top 10 by absolute LDA score within each Timepoint x Enrich_group
Top10_LEFSE_5plus <- merged_LEFSE_5plus %>%
  group_by(Timepoint, Enrich_group) %>%
  slice_max(order_by = abs(LDA_score), n = 10) %>%
  ungroup()

Top10_LEFSE_5plus <- data.frame(Top10_LEFSE_5plus)

write.csv(
  Top10_LEFSE_5plus,
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/Top10_LEFSE_5plusyears.csv",
  row.names = FALSE
)

Top10_LEFSE_5plus <- read.csv(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/Top10_LEFSE_5plusyears.csv",
  check.names = FALSE
)

# ── Step 5: Split by timepoint for plotting ───────────────────────────────────

D01_plot_5plus  <- Top10_LEFSE_5plus %>% filter(Timepoint == "D-01")

D04_plot_5plus  <- Top10_LEFSE_5plus %>% filter(Timepoint == "D-04")

D180_plot_5plus <- Top10_LEFSE_5plus %>% filter(Timepoint == "D-180")

# ── Step 6: LEfSe plot, D-01 ──────────────────────────────────────────────────

# Header with the direction of each group
header_plot_01_5plus <- ggplot() +
  annotate("text", x = -1.1, y = 0.5, label = "Placebo",
           fontface = "bold", size = 5) +
  annotate("text", x = 1.1, y = 0.5, label = "Azithromycin",
           fontface = "bold", size = 5) +
  xlim(-2.0, 2.0) +
  ylim(0, 1) +
  theme_void()

# Bars filled by -log10(p-value)
main_plot_01_5plus <- ggplot(
  D01_plot_5plus,
  aes(x = reorder(Differential_Taxa, LDA_score),
      y = LDA_score,
      fill = -log10(pvalue))
) +
  geom_col(width = 0.72, color = "black", linewidth = 0.3) +
  coord_flip() +
  scale_fill_gradient(low = "#FEE8C8", high = "#B30000",
                      name = expression(-log[10](p))) +
  scale_y_continuous(
    limits = c(-2.65, 2.65),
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

final_plot_01_5plus <- header_plot_01_5plus / main_plot_01_5plus +
  plot_layout(heights = c(0.7, 8))

Final_LEFSE_Plot_01_5plus <- final_plot_01_5plus +
  plot_annotation(
    title = "LEfSe Biomarkers at D01 — Age: \u22655 years",
    theme = theme(plot.title = element_text(
      hjust = 0.65, face = "bold", size = 20,
      margin = margin(b = 10)
    ))
  )

Final_LEFSE_Plot_01_5plus

ggsave(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/LEFSE_D01_5plusyears.png",
  plot     = Final_LEFSE_Plot_01_5plus,
  width    = 8, height = 8, dpi = 800
)

# ── Step 7: LEfSe plot, D-04 ──────────────────────────────────────────────────

# Header with the direction of each group
header_plot_04_5plus <- ggplot() +
  annotate("text", x = -1.1, y = 0.5, label = "Placebo",
           fontface = "bold", size = 5) +
  annotate("text", x = 1.1, y = 0.5, label = "Azithromycin",
           fontface = "bold", size = 5) +
  xlim(-2.0, 2.0) +
  ylim(0, 1) +
  theme_void()

# Bars filled by -log10(p-value)
main_plot_04_5plus <- ggplot(
  D04_plot_5plus,
  aes(x = reorder(Differential_Taxa, LDA_score),
      y = LDA_score,
      fill = -log10(pvalue))
) +
  geom_col(width = 0.72, color = "black", linewidth = 0.3) +
  coord_flip() +
  scale_fill_gradient(low = "#FEE8C8", high = "#B30000",
                      name = expression(-log[10](p))) +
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

final_plot_04_5plus <- header_plot_04_5plus / main_plot_04_5plus +
  plot_layout(heights = c(0.7, 8))

Final_LEFSE_Plot_04_5plus <- final_plot_04_5plus +
  plot_annotation(
    title = "LEfSe Biomarkers at D04 — Age: \u22655 years",
    theme = theme(plot.title = element_text(
      hjust = 0.5, face = "bold", size = 20,
      margin = margin(b = 10)
    ))
  )

Final_LEFSE_Plot_04_5plus

ggsave(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/LEFSE_D04_5plusyears.png",
  plot     = Final_LEFSE_Plot_04_5plus,
  width    = 8, height = 8, dpi = 800
)

# ── Step 8: LEfSe plot, D-180 ─────────────────────────────────────────────────

# Header with the direction of each group
header_plot_180_5plus <- ggplot() +
  annotate("text", x = -1.1, y = 0.5, label = "Placebo",
           fontface = "bold", size = 5) +
  annotate("text", x = 1.1, y = 0.5, label = "Azithromycin",
           fontface = "bold", size = 5) +
  xlim(-2.0, 2.0) +
  ylim(0, 1) +
  theme_void()

# Bars filled by -log10(p-value)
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

final_plot_180_5plus <- header_plot_180_5plus / main_plot_180_5plus +
  plot_layout(heights = c(0.7, 8))

Final_LEFSE_Plot_180_5plus <- final_plot_180_5plus +
  plot_annotation(
    title = "LEfSe Biomarkers at D180 — Age: \u22655 years",
    theme = theme(plot.title = element_text(
      hjust = 0.5, face = "bold", size = 20,
      margin = margin(b = 10)
    ))
  )

Final_LEFSE_Plot_180_5plus

ggsave(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Age/5_or_greater/LEFSE_D180_5plusyears.png",
  plot     = Final_LEFSE_Plot_180_5plus,
  width    = 8, height = 8, dpi = 800
)
