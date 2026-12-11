setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species")
getwd()
#===========================================================================
#   Placebo      : D-01 vs D-04 , D-04 vs D-180 , D-01 vs D-180
#   Azithromycin : D-01 vs D-04 , D-04 vs D-180 , D-01 vs D-180
#
# Sign: LDA_score < 0 = enriched at the EARLIER day (left of the plot)
#       LDA_score > 0 = enriched at the LATER day   (right of the plot)
#===========================================================================
library(dplyr)
library(ggplot2)
library(phyloseq)
library(microbiomeMarker)
library(patchwork)
list.files()
rm(list = ls());gc()
out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/6.Differential_Analysis_Timepoints"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
#-----------------------------------------------------------------------------
Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv",check.names = F)
dim(Merged_Meta)
#-------------------------- Done -----------------------------------------------------
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")
#===========================================================================
# SUBSET THE TWO ARMS
#===========================================================================
Physeq_PLA <- subset_samples(Physeq_Species, Treatmentcode == "Placebo")
Physeq_PLA <- prune_taxa(taxa_sums(Physeq_PLA) > 0, Physeq_PLA)

Physeq_AZM <- subset_samples(Physeq_Species, Treatmentcode == "Azithromycin")
Physeq_AZM <- prune_taxa(taxa_sums(Physeq_AZM) > 0, Physeq_AZM)

table(sample_data(Physeq_PLA)$TP)
table(sample_data(Physeq_AZM)$TP)

set.seed(123)

#===========================================================================
# PLACEBO: D-01 vs D-04
#===========================================================================
ps_PLA_01_04 <- subset_samples(Physeq_PLA, TP %in% c("D-01", "D-04"))
ps_PLA_01_04 <- prune_taxa(taxa_sums(ps_PLA_01_04) > 0, ps_PLA_01_04)
table(sample_data(ps_PLA_01_04)$TP)

lefse_PLA_01_04 <- run_lefse(
  ps = ps_PLA_01_04, norm = "CPM",
  group = "TP",
  kw_cutoff = 0.05, wilcoxon_cutoff = 0.05, lda_cutoff = 1,
  taxa_rank = "none")

PLA_01_04 <- data.frame(marker_table(lefse_PLA_01_04))

PLA_01_04$Arm      <- "Placebo"
PLA_01_04$Earlier  <- "D-01"
PLA_01_04$Later    <- "D-04"
PLA_01_04$Contrast <- "Placebo: D-01 vs D-04"

#===========================================================================
# PLACEBO: D-04 vs D-180
#===========================================================================
ps_PLA_04_180 <- subset_samples(Physeq_PLA, TP %in% c("D-04", "D-180"))
ps_PLA_04_180 <- prune_taxa(taxa_sums(ps_PLA_04_180) > 0, ps_PLA_04_180)
table(sample_data(ps_PLA_04_180)$TP)

lefse_PLA_04_180 <- run_lefse(
  ps = ps_PLA_04_180, norm = "CPM",
  group = "TP",
  kw_cutoff = 0.05, wilcoxon_cutoff = 0.05, lda_cutoff = 1,
  taxa_rank = "none")

PLA_04_180 <- data.frame(marker_table(lefse_PLA_04_180))
PLA_04_180$Arm      <- "Placebo"
PLA_04_180$Earlier  <- "D-04"
PLA_04_180$Later    <- "D-180"
PLA_04_180$Contrast <- "Placebo: D-04 vs D-180"

#===========================================================================
# PLACEBO: D-01 vs D-180
#===========================================================================
ps_PLA_01_180 <- subset_samples(Physeq_PLA, TP %in% c("D-01", "D-180"))
ps_PLA_01_180 <- prune_taxa(taxa_sums(ps_PLA_01_180) > 0, ps_PLA_01_180)
table(sample_data(ps_PLA_01_180)$TP)

lefse_PLA_01_180 <- run_lefse(
  ps = ps_PLA_01_180, norm = "CPM",
  group = "TP",
  kw_cutoff = 0.05, wilcoxon_cutoff = 0.05, lda_cutoff = 1,
  taxa_rank = "none")

PLA_01_180 <- data.frame(marker_table(lefse_PLA_01_180))
PLA_01_180$Arm      <- "Placebo"
PLA_01_180$Earlier  <- "D-01"
PLA_01_180$Later    <- "D-180"
PLA_01_180$Contrast <- "Placebo: D-01 vs D-180"

#===========================================================================
# AZITHROMYCIN: D-01 vs D-04
#===========================================================================
ps_AZM_01_04 <- subset_samples(Physeq_AZM, TP %in% c("D-01", "D-04"))
ps_AZM_01_04 <- prune_taxa(taxa_sums(ps_AZM_01_04) > 0, ps_AZM_01_04)
table(sample_data(ps_AZM_01_04)$TP)

lefse_AZM_01_04 <- run_lefse(
  ps = ps_AZM_01_04, norm = "CPM",
  group = "TP",
  kw_cutoff = 0.05, wilcoxon_cutoff = 0.05, lda_cutoff = 1,
  taxa_rank = "none")

AZM_01_04 <- data.frame(marker_table(lefse_AZM_01_04))
AZM_01_04$Arm      <- "Azithromycin"
AZM_01_04$Earlier  <- "D-01"
AZM_01_04$Later    <- "D-04"
AZM_01_04$Contrast <- "Azithromycin: D-01 vs D-04"

#===========================================================================
# AZITHROMYCIN: D-04 vs D-180
#===========================================================================
ps_AZM_04_180 <- subset_samples(Physeq_AZM, TP %in% c("D-04", "D-180"))
ps_AZM_04_180 <- prune_taxa(taxa_sums(ps_AZM_04_180) > 0, ps_AZM_04_180)
table(sample_data(ps_AZM_04_180)$TP)

lefse_AZM_04_180 <- run_lefse(
  ps = ps_AZM_04_180, norm = "CPM",
  group = "TP",
  kw_cutoff = 0.05, wilcoxon_cutoff = 0.05, lda_cutoff = 1,
  taxa_rank = "none")

AZM_04_180 <- data.frame(marker_table(lefse_AZM_04_180))
AZM_04_180$Arm      <- "Azithromycin"
AZM_04_180$Earlier  <- "D-04"
AZM_04_180$Later    <- "D-180"
AZM_04_180$Contrast <- "Azithromycin: D-04 vs D-180"

#===========================================================================
# AZITHROMYCIN: D-01 vs D-180
#===========================================================================
ps_AZM_01_180 <- subset_samples(Physeq_AZM, TP %in% c("D-01", "D-180"))
ps_AZM_01_180 <- prune_taxa(taxa_sums(ps_AZM_01_180) > 0, ps_AZM_01_180)
table(sample_data(ps_AZM_01_180)$TP)

lefse_AZM_01_180 <- run_lefse(
  ps = ps_AZM_01_180, norm = "CPM",
  group = "TP",
  kw_cutoff = 0.05, wilcoxon_cutoff = 0.05, lda_cutoff = 1,
  taxa_rank = "none")

AZM_01_180 <- data.frame(marker_table(lefse_AZM_01_180))
AZM_01_180$Arm      <- "Azithromycin"
AZM_01_180$Earlier  <- "D-01"
AZM_01_180$Later    <- "D-180"
AZM_01_180$Contrast <- "Azithromycin: D-01 vs D-180"

#===========================================================================
# MERGE, SIGN, BH
#===========================================================================
merged_LEFSE_TP <- rbind(PLA_01_04, PLA_04_180, PLA_01_180,
                         AZM_01_04, AZM_04_180, AZM_01_180) %>%
  rename(Differential_Taxa = feature,
         LDA_score         = ef_lda,
         Enrich_group      = enrich_group) %>%
  mutate(LDA_score = if_else(Enrich_group == Earlier, -1 * LDA_score, LDA_score))

head(merged_LEFSE_TP)

merged_LEFSE_TP <- merged_LEFSE_TP %>%
  group_by(Contrast) %>%
  mutate(padj_BH = p.adjust(pvalue, method = "BH")) %>%
  ungroup()

merged_LEFSE_TP %>%group_by(Contrast) %>%summarise(n_markers = n(),n_sig_padj_BH = sum(padj_BH < 0.05))

write.csv(merged_LEFSE_TP,file.path(out_dir, "merged_LEFSE_within_arm_timepoints.csv"),row.names = FALSE)

merged_LEFSE_TP <- read.csv(
  file.path(out_dir, "merged_LEFSE_within_arm_timepoints.csv"), check.names = FALSE)

#===========================================================================
# TOP 10 PER SIDE
#===========================================================================
Top10_LEFSE_TP <- merged_LEFSE_TP %>%
  group_by(Contrast, Enrich_group) %>%
  slice_max(order_by = abs(LDA_score), n = 10) %>%
  ungroup()

Top10_LEFSE_TP <- data.frame(Top10_LEFSE_TP)

write.csv(Top10_LEFSE_TP,
          file.path(out_dir, "Top10_LEFSE_within_arm_timepoints.csv"),
          row.names = FALSE)

Top10_LEFSE_TP <- read.csv(
  file.path(out_dir, "Top10_LEFSE_within_arm_timepoints.csv"), check.names = FALSE)

PLA_01_04_plot  <- Top10_LEFSE_TP %>% filter(Contrast == "Placebo: D-01 vs D-04")
PLA_04_180_plot <- Top10_LEFSE_TP %>% filter(Contrast == "Placebo: D-04 vs D-180")
PLA_01_180_plot <- Top10_LEFSE_TP %>% filter(Contrast == "Placebo: D-01 vs D-180")
AZM_01_04_plot  <- Top10_LEFSE_TP %>% filter(Contrast == "Azithromycin: D-01 vs D-04")
AZM_04_180_plot <- Top10_LEFSE_TP %>% filter(Contrast == "Azithromycin: D-04 vs D-180")
AZM_01_180_plot <- Top10_LEFSE_TP %>% filter(Contrast == "Azithromycin: D-01 vs D-180")


#=====================================================================================
# PLOT 1 — PLACEBO: D-01 vs D-04
#===========================================================================
header_plot_PLA_01_04 <- ggplot() +
  annotate("text",x = -1.1,y = 0.5,label = "D-01",fontface = "bold",size = 5) +
  annotate("text",x = 1.1,y = 0.5,label = "D-04",fontface = "bold",size = 5) +
  xlim(-2.0, 2.0) + ylim(0, 1) + theme_void()

main_plot_PLA_01_04 <- ggplot(PLA_01_04_plot,
                              aes(x = reorder(Differential_Taxa, LDA_score),
                                  y = LDA_score,fill = -log10(padj_BH))) +
  geom_col(width = 0.72,color = "black",linewidth = 0.3) +
  coord_flip() +
  scale_fill_gradient(low = "#FEE8C8",high = "#B30000",
                      name = expression(-log[10](padj))) +
  scale_y_continuous(
    limits = c(-1, 1) * max(abs(PLA_01_04_plot$LDA_score)) * 1.15,
    breaks = seq(-5, 5, 1),
    expand = expansion(mult = c(0.02, 0.02))) +
  labs(x = NULL,y = "LDA Score") +
  theme_classic(base_size = 15) +
  theme(
    axis.text.y = element_text(face = "italic",size = 11),
    axis.text.x = element_text(size = 11),
    axis.title.x = element_text(face = "bold",size = 15),
    legend.title = element_text(face = "bold"),
    panel.border = element_rect(color = "black",fill = NA,linewidth = 0.8))

final_plot_PLA_01_04 <- header_plot_PLA_01_04 / main_plot_PLA_01_04 + plot_layout(heights = c(0.7, 8))

Final_LEFSE_PLA_01_04 <- final_plot_PLA_01_04 + plot_annotation(
  title = "LEfSe Biomarkers: Placebo, D-01 vs D-04",
  theme = theme(plot.title = element_text(
    hjust = 0.5,face = "bold",size = 20,
    margin = margin(b = 10))))

Final_LEFSE_PLA_01_04

ggsave(filename = file.path(out_dir, "LEFSE_Placebo_D01_vs_D04.png"),
       plot = Final_LEFSE_PLA_01_04,width = 8,height = 8,dpi = 800)


#===========================================================================
# PLOT 2 — PLACEBO: D-04 vs D-180
#===========================================================================
header_plot_PLA_04_180 <- ggplot() +
  annotate("text",x = -1.1,y = 0.5,label = "D-04",fontface = "bold",size = 5) +
  annotate("text",x = 1.1,y = 0.5,label = "D-180",fontface = "bold",size = 5) +
  xlim(-2.0, 2.0) + ylim(0, 1) + theme_void()

main_plot_PLA_04_180 <- ggplot(PLA_04_180_plot,
                               aes(x = reorder(Differential_Taxa, LDA_score),
                                   y = LDA_score,fill = -log10(padj_BH))) +
  geom_col(width = 0.72,color = "black",linewidth = 0.3) +
  coord_flip() +
  scale_fill_gradient(low = "#FEE8C8",high = "#B30000",
                      name = expression(-log[10](padj))) +
  scale_y_continuous(
    limits = c(-1, 1) * max(abs(PLA_04_180_plot$LDA_score)) * 1.15,
    breaks = seq(-5, 5, 1),
    expand = expansion(mult = c(0.02, 0.02))) +
  labs(x = NULL,y = "LDA Score") +
  theme_classic(base_size = 15) +
  theme(
    axis.text.y = element_text(face = "italic",size = 11),
    axis.text.x = element_text(size = 11),
    axis.title.x = element_text(face = "bold",size = 15),
    legend.title = element_text(face = "bold"),
    panel.border = element_rect(color = "black",fill = NA,linewidth = 0.8))

final_plot_PLA_04_180 <- header_plot_PLA_04_180 / main_plot_PLA_04_180 + plot_layout(heights = c(0.7, 8))

Final_LEFSE_PLA_04_180 <- final_plot_PLA_04_180 + plot_annotation(
  title = "LEfSe Biomarkers: Placebo, D-04 vs D-180",
  theme = theme(plot.title = element_text(
    hjust = 0.5,face = "bold",size = 20,
    margin = margin(b = 10))))

Final_LEFSE_PLA_04_180

ggsave(filename = file.path(out_dir, "LEFSE_Placebo_D04_vs_D180.png"),
       plot = Final_LEFSE_PLA_04_180,width = 8,height = 8,dpi = 800)


#===========================================================================
# PLOT 3 — PLACEBO: D-01 vs D-180
#===========================================================================
header_plot_PLA_01_180 <- ggplot() +
  annotate("text",x = -1.1,y = 0.5,label = "D-01",fontface = "bold",size = 5) +
  annotate("text",x = 1.1,y = 0.5,label = "D-180",fontface = "bold",size = 5) +
  xlim(-2.0, 2.0) + ylim(0, 1) + theme_void()

main_plot_PLA_01_180 <- ggplot(PLA_01_180_plot,
                               aes(x = reorder(Differential_Taxa, LDA_score),
                                   y = LDA_score,fill = -log10(padj_BH))) +
  geom_col(width = 0.72,color = "black",linewidth = 0.3) +
  coord_flip() +
  scale_fill_gradient(low = "#FEE8C8",high = "#B30000",
                      name = expression(-log[10](padj))) +
  scale_y_continuous(
    limits = c(-1, 1) * max(abs(PLA_01_180_plot$LDA_score)) * 1.15,
    breaks = seq(-5, 5, 1),
    expand = expansion(mult = c(0.02, 0.02))) +
  labs(x = NULL,y = "LDA Score") +
  theme_classic(base_size = 15) +
  theme(
    axis.text.y = element_text(face = "italic",size = 11),
    axis.text.x = element_text(size = 11),
    axis.title.x = element_text(face = "bold",size = 15),
    legend.title = element_text(face = "bold"),
    panel.border = element_rect(color = "black",fill = NA,linewidth = 0.8))

final_plot_PLA_01_180 <- header_plot_PLA_01_180 / main_plot_PLA_01_180 + plot_layout(heights = c(0.7, 8))

Final_LEFSE_PLA_01_180 <- final_plot_PLA_01_180 + plot_annotation(
  title = "LEfSe Biomarkers: Placebo, D-01 vs D-180",
  theme = theme(plot.title = element_text(
    hjust = 0.5,face = "bold",size = 20,
    margin = margin(b = 10))))

Final_LEFSE_PLA_01_180

ggsave(filename = file.path(out_dir, "LEFSE_Placebo_D01_vs_D180.png"),
       plot = Final_LEFSE_PLA_01_180,width = 8,height = 8,dpi = 800)


#===========================================================================
# PLOT 4 — AZITHROMYCIN: D-01 vs D-04
#===========================================================================
header_plot_AZM_01_04 <- ggplot() +
  annotate("text",x = -1.1,y = 0.5,label = "D-01",fontface = "bold",size = 5) +
  annotate("text",x = 1.1,y = 0.5,label = "D-04",fontface = "bold",size = 5) +
  xlim(-2.0, 2.0) + ylim(0, 1) + theme_void()

main_plot_AZM_01_04 <- ggplot(AZM_01_04_plot,
                              aes(x = reorder(Differential_Taxa, LDA_score),
                                  y = LDA_score,fill = -log10(padj_BH))) +
  geom_col(width = 0.72,color = "black",linewidth = 0.3) +
  coord_flip() +
  scale_fill_gradient(low = "#FEE8C8",high = "#B30000",
                      name = expression(-log[10](padj))) +
  scale_y_continuous(
    limits = c(-1, 1) * max(abs(AZM_01_04_plot$LDA_score)) * 1.15,
    breaks = seq(-5, 5, 1),
    expand = expansion(mult = c(0.02, 0.02))) +
  labs(x = NULL,y = "LDA Score") +
  theme_classic(base_size = 15) +
  theme(
    axis.text.y = element_text(face = "italic",size = 11),
    axis.text.x = element_text(size = 11),
    axis.title.x = element_text(face = "bold",size = 15),
    legend.title = element_text(face = "bold"),
    panel.border = element_rect(color = "black",fill = NA,linewidth = 0.8))

final_plot_AZM_01_04 <- header_plot_AZM_01_04 / main_plot_AZM_01_04 + plot_layout(heights = c(0.7, 8))

Final_LEFSE_AZM_01_04 <- final_plot_AZM_01_04 + plot_annotation(
  title = "LEfSe Biomarkers: Azithromycin, D-01 vs D-04",
  theme = theme(plot.title = element_text(
    hjust = 0.5,face = "bold",size = 20,
    margin = margin(b = 10))))

Final_LEFSE_AZM_01_04

ggsave(filename = file.path(out_dir, "LEFSE_Azithromycin_D01_vs_D04.png"),
       plot = Final_LEFSE_AZM_01_04,width = 8,height = 8,dpi = 800)

#===========================================================================
# PLOT 5 — AZITHROMYCIN: D-04 vs D-180
#===========================================================================
header_plot_AZM_04_180 <- ggplot() +
  annotate("text",x = -1.1,y = 0.5,label = "D-04",fontface = "bold",size = 5) +
  annotate("text",x = 1.1,y = 0.5,label = "D-180",fontface = "bold",size = 5) +
  xlim(-2.0, 2.0) + ylim(0, 1) + theme_void()

main_plot_AZM_04_180 <- ggplot(AZM_04_180_plot,
                               aes(x = reorder(Differential_Taxa, LDA_score),
                                   y = LDA_score,fill = -log10(padj_BH))) +
  geom_col(width = 0.72,color = "black",linewidth = 0.3) +
  coord_flip() +
  scale_fill_gradient(low = "#FEE8C8",high = "#B30000",
                      name = expression(-log[10](padj))) +
  scale_y_continuous(
    limits = c(-1, 1) * max(abs(AZM_04_180_plot$LDA_score)) * 1.15,
    breaks = seq(-5, 5, 1),
    expand = expansion(mult = c(0.02, 0.02))) +
  labs(x = NULL,y = "LDA Score") +
  theme_classic(base_size = 15) +
  theme(
    axis.text.y = element_text(face = "italic",size = 11),
    axis.text.x = element_text(size = 11),
    axis.title.x = element_text(face = "bold",size = 15),
    legend.title = element_text(face = "bold"),
    panel.border = element_rect(color = "black",fill = NA,linewidth = 0.8))

final_plot_AZM_04_180 <- header_plot_AZM_04_180 / main_plot_AZM_04_180 + plot_layout(heights = c(0.7, 8))

Final_LEFSE_AZM_04_180 <- final_plot_AZM_04_180 + plot_annotation(
  title = "LEfSe Biomarkers: Azithromycin, D-04 vs D-180",
  theme = theme(plot.title = element_text(
    hjust = 0.5,face = "bold",size = 20,
    margin = margin(b = 10))))

Final_LEFSE_AZM_04_180

ggsave(filename = file.path(out_dir, "LEFSE_Azithromycin_D04_vs_D180.png"),
       plot = Final_LEFSE_AZM_04_180,width = 8,height = 8,dpi = 800)


#===========================================================================
# PLOT 6 — AZITHROMYCIN: D-01 vs D-180
#===========================================================================
header_plot_AZM_01_180 <- ggplot() +
  annotate("text",x = -1.1,y = 0.5,label = "D-01",fontface = "bold",size = 5) +
  annotate("text",x = 1.1,y = 0.5,label = "D-180",fontface = "bold",size = 5) +
  xlim(-2.0, 2.0) + ylim(0, 1) + theme_void()

main_plot_AZM_01_180 <- ggplot(AZM_01_180_plot,
                               aes(x = reorder(Differential_Taxa, LDA_score),
                                   y = LDA_score,fill = -log10(padj_BH))) +
  geom_col(width = 0.72,color = "black",linewidth = 0.3) +
  coord_flip() +
  scale_fill_gradient(low = "#FEE8C8",high = "#B30000",
                      name = expression(-log[10](padj))) +
  scale_y_continuous(
    limits = c(-1, 1) * max(abs(AZM_01_180_plot$LDA_score)) * 1.15,
    breaks = seq(-5, 5, 1),
    expand = expansion(mult = c(0.02, 0.02))) +
  labs(x = NULL,y = "LDA Score") +
  theme_classic(base_size = 15) +
  theme(
    axis.text.y = element_text(face = "italic",size = 11),
    axis.text.x = element_text(size = 11),
    axis.title.x = element_text(face = "bold",size = 15),
    legend.title = element_text(face = "bold"),
    panel.border = element_rect(color = "black",fill = NA,linewidth = 0.8))

final_plot_AZM_01_180 <- header_plot_AZM_01_180 / main_plot_AZM_01_180 + plot_layout(heights = c(0.7, 8))

Final_LEFSE_AZM_01_180 <- final_plot_AZM_01_180 + plot_annotation(
  title = "LEfSe Biomarkers: Azithromycin, D-01 vs D-180",
  theme = theme(plot.title = element_text(
    hjust = 0.5,face = "bold",size = 20,
    margin = margin(b = 10))))

Final_LEFSE_AZM_01_180

ggsave(filename = file.path(out_dir, "LEFSE_Azithromycin_D01_vs_D180.png"),
       plot = Final_LEFSE_AZM_01_180,width = 8,height = 8,dpi = 800)

#---------------------------------------------------------------------------

