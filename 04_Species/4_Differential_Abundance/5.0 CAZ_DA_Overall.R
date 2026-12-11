#------------------- Set Directory------------------------------------------------
setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species")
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
library(microbiomeMarker)

#-----------------------------------------------------------------------------
list.files()
rm(list = ls());gc()
#dev.off()

Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv",check.names = F)
dim(Merged_Meta)
#-------------------------- Done -----------------------------------------------------
Physeq_Species <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species.rds")
#--------------------------------------------------------------------------------------------
#-------------------Differential abundence from phyloseq data overall--------------------------------------------------------------

set.seed(123)
timepoints <- c("D-01", "D-04", "D-180")
lefse_list <- list()
marker_tables <- list()
for(tp in timepoints){
  ps_sub <- subset_samples(Physeq_Species, TP == tp)
  ps_sub <- prune_taxa(taxa_sums(ps_sub) > 0, ps_sub)
  lefse_list[[tp]] <- run_lefse(
    ps = ps_sub,norm = "CPM",
    group = "Treatmentcode",
    kw_cutoff = 0.05,wilcoxon_cutoff = 0.05,lda_cutoff = 1,
    taxa_rank = "none")
  marker_tables[[tp]] <- marker_table(lefse_list[[tp]])
}


#------------------------------------------------------------------------------
D01  <- marker_tables[["D-01"]]

D04  <- marker_tables[["D-04"]]

D180 <- marker_tables[["D-180"]]

D01$Timepoint  <- "D-01"
D04$Timepoint  <- "D-04"
D180$Timepoint <- "D-180"
#-------------------------------------------------------------------------------
merged_LEFSE_overall <- rbind(D01,D04,D180)%>%rename(Differential_Taxa =feature ,LDA_score =ef_lda,Enrich_group =enrich_group)%>%mutate(LDA_score=if_else(Enrich_group=="Placebo",-1*LDA_score,LDA_score))
head(merged_LEFSE_overall)
write.csv(merged_LEFSE_overall,
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/5.Differential_Analysis_Overall/merged_LEFSE_overall_All_Timepoints.csv",
  row.names = FALSE)

merged_LEFSE_overall <-read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/5.Differential_Analysis_Overall/merged_LEFSE_overall_All_Timepoints.csv", check.names = F)

merged_LEFSE_overall <- merged_LEFSE_overall %>%
  group_by(Timepoint) %>%
  mutate(padj_BH = p.adjust(pvalue, method = "BH")) %>%
  ungroup()


merged_LEFSE_overall %>%
  group_by(Timepoint) %>%
  summarise(
    n_markers          = n(),
    n_sig_padj_BH       = sum(padj_BH < 0.05))

#-------------------------------------------------------------------------------
# TOP 10
Top10_LEFSE_overall <- merged_LEFSE_overall %>%group_by(Timepoint, Enrich_group) %>%slice_max(order_by = abs(LDA_score), n = 10) %>%ungroup()

Top10_LEFSE_overall <- data.frame(Top10_LEFSE_overall)
#---------------------------------------------------------------
write.csv(Top10_LEFSE_overall,"/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/5.Differential_Analysis_Overall/Top10_LEFSE_overall.csv",row.names = FALSE)
Top10_LEFSE_overall <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/5.Differential_Analysis_Overall/Top10_LEFSE_overall.csv",check.names = F)
#-------------------------------------------------------------------------------
#-----------------------
library(ggplot2)
library(dplyr)
D01_plot  <- Top10_LEFSE_overall %>% filter(Timepoint == "D-01")
D04_plot  <- Top10_LEFSE_overall %>% filter(Timepoint == "D-04")
D180_plot <- Top10_LEFSE_overall %>% filter(Timepoint == "D-180")
#-------------------------------------------------------------------------------

#_-------------- Final Polished for all ----------------------------------
#https://rpubs.com/Mentors_Ubiqum/geom_col_1
#----------------------------------------------------------------------
library(ggplot2)
library(patchwork)
#==============================
# HEADER PLOT for DAY 01
#==============================
header_plot_01 <- ggplot() +
                  annotate("text",x = -1.1,y = 0.5,label = "Placebo",fontface = "bold",size = 5) +
                  annotate("text",x = 1.1,y = 0.5,label = "Azithromycin",fontface = "bold",size = 5) +
                  xlim(-2.0, 2.0) + ylim(0, 1) + theme_void()

#==============================
# MAIN PLOT DAY 01
#==============================
main_plot_01 <- ggplot(D01_plot,
                aes(x = reorder(Differential_Taxa, LDA_score),
                    y = LDA_score,fill = -log10(pvalue))) +
                geom_col(width = 0.72,color = "black",linewidth = 0.3) +
                coord_flip() +
  
  #geom_hline(yintercept = 0,linewidth = 1) +
  #geom_hline(yintercept = c(-2, 2),linetype = "dotted",color = "grey40",linewidth = 0.6) +
  
                scale_fill_gradient(low = "#FEE8C8",high = "#B30000",
                                    name = expression(-log[10](p))) +
  
                scale_y_continuous(
                limits = c(-2.5, 2.4),
                breaks = seq(-2, 2, 1),
                expand = expansion(mult = c(0.02, 0.02))) +
                labs(x = NULL,y = "LDA Score") +
                theme_classic(base_size = 15) +
                theme(
                axis.text.y = element_text(face = "italic",size = 11),
                axis.text.x = element_text(size = 11),
                axis.title.x = element_text(face = "bold",size = 15),
                legend.title = element_text(face = "bold"),
                panel.border = element_rect(color = "black",fill = NA,linewidth = 0.8))

#==============================
# COMBINE 01
#==============================
final_plot_01 <- header_plot_01 / main_plot_01 +plot_layout(heights = c(0.7, 8))

#==============================
# ADD TITLE 01
#==============================
Final_LEFSE_Plot_01 <- final_plot_01 + plot_annotation(
                       title = "LEfSe Biomarkers at D01",
                       theme = theme(plot.title = element_text(
                       hjust = 0.65,face = "bold",size = 22,
                       margin = margin(b = 10))))

# SHOW
Final_LEFSE_Plot_01

# SAVE
ggsave(filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/5.Differential_Analysis_Overall/LEFSE_D01_Overall.png",
           plot = Final_LEFSE_Plot_01,width = 8,height = 8,dpi = 800)
#-------------------------------------

#==============================
# HEADER PLOT for DAY 04
#==============================
header_plot_04 <- ggplot() +
                  annotate("text",x = -1.1,y = 0.5,label = "Placebo",fontface = "bold",size = 5) +
                  annotate("text",x = 1.1,y = 0.5,label = "Azithromycin",fontface = "bold",size = 5) +
                  xlim(-2.0, 2.0) +
                  ylim(0, 1) + 
                  theme_void()

#==============================
# MAIN PLOT DAY 04
#==============================
main_plot_04 <- ggplot(D04_plot,aes(x = reorder(Differential_Taxa, LDA_score),
                                    y = LDA_score,fill = -log10(pvalue))) +
                geom_col(width = 0.72,color = "black",
                linewidth = 0.3) +
                coord_flip() +
                #geom_hline(yintercept = 0,linewidth = 1) +
                # geom_hline(yintercept = c(-2, 2), linetype = "dotted",color = "grey40",linewidth = 0.6) +
  
                scale_fill_gradient(low = "#FEE8C8",high = "#B30000",
                      name = expression(-log[10](p))) +
  
                scale_y_continuous(limits = c(-3.0, 3.0),
                     breaks = seq(-2, 2, 1),
                     expand = expansion(mult = c(0.02, 0.02))) +
                labs(x = NULL,y = "LDA Score") +
                theme_classic(base_size = 15) +
  
                theme(axis.text.y = element_text(face = "italic",size = 11),
                axis.text.x = element_text(size = 11),
                axis.title.x = element_text(face = "bold",size = 15),
                legend.title = element_text(face = "bold"),
                panel.border = element_rect(color = "black",fill = NA,linewidth = 0.8))

#==============================
# COMBINE 04
#==============================
final_plot_04 <- header_plot_04 / main_plot_04 +plot_layout(heights = c(0.7, 8))

#==============================
# ADD TITLE 04
#==============================
Final_LEFSE_Plot_04 <- final_plot_04 +
                       plot_annotation(
                       title = "LEfSe Biomarkers at D04",
                       theme = theme(plot.title = element_text(
                       hjust = 0.5,face = "bold",
                       size = 22,margin = margin(b = 10))))

# SHOW
Final_LEFSE_Plot_04

# SAVE
ggsave(
  filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/5.Differential_Analysis_Overall/LEFSE_D04_Overall.png",
  plot = Final_LEFSE_Plot_04,width = 8,height = 8,dpi = 800)

#----------------------------------------------------------------------------------
#-------------------------------------------------------------------------------------------------------
#------------------------------- Differential taxa from lefse at day 04 line graph -----------
# ===============================
# 1. Load libraries
# ===============================
library(dplyr)

library(ggplot2)
library(scales)
# ===============================
# 2. Helper function (SE)
# ===============================
se <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))
# ===============================
# 3. Load data
# ===============================
Physeq_Species_LF <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species_LF.rds")
#table(is.na(Physeq_Species_LF$TP))
# ===============================
# 4. Aggregate with MEAN + SE
# ===============================
Physeq_Species_LF_V2 <- Physeq_Species_LF %>%
  group_by(Species, TP, Treatmentcode) %>%summarise(
    mean_abundance = mean(Abundance, na.rm = TRUE),
    se = se(Abundance),.groups = "drop")
# ===============================
# 5. Select LEfSe species
# ===============================

azm_species <- c(
  "Streptococcus lutetiensis",
  "Streptococcus pasteurianus",
  "Streptococcus gallolyticus",
  "Faecalibacterium hominis (ex Afrizal et al. 2022)",
  "Catenibacterium sp. co_0103",
  "Roseburia faecis",
  "Faecalibacterium duncaniae",
  "Mediterraneibacter gnavus",
  "Faecalibacterium sp. IP-3-29",
  "Catenibacterium mitsuokai"
)
df_sp <- Physeq_Species_LF_V2 %>%filter(Species %in% azm_species) %>%
  mutate(Abundance_pct = mean_abundance * 100,
         se_pct = se * 100,Species = factor(Species, levels = azm_species),
         TP = factor(TP, levels = c("D-01", "D-04", "D-180")),
         Treatmentcode = factor(Treatmentcode, levels = c("Placebo", "Azithromycin")))

# ===============================
# 6. Plot (Mean ± SE)
# ===============================
#-----------------------
library(scales)
p <- ggplot(df_sp,
            aes(x = TP,
                y = Abundance_pct,
                color = Treatmentcode,
                group = Treatmentcode)) +
  # Error bars
  geom_errorbar(aes(ymin = Abundance_pct - se_pct,
                    ymax = Abundance_pct + se_pct),
                width = 0.08,linewidth = 0.7,alpha = 0.6) +
  # Line + points
  geom_line(linewidth = 1.3) +
  geom_point(size = 2.5) +
  facet_wrap(~Species,ncol = 4,scales = "free_y") +
  # 🔥 AUTO nice breaks
  scale_y_continuous(
    breaks = pretty_breaks(n = 4),   # automatically nice values
    labels = function(x) sprintf("%.2f%%", x),
    expand = expansion(mult = c(0.02, 0.08))) +
  scale_color_manual(values = c("Placebo" = "#4DBBD5","Azithromycin" = "#E64B35")) +
  labs(title = "D04 Azithromycin-Enriched Species",
       x = "Time Point",
       y = "Mean Relative Abundance (%)") +
  theme_bw(base_size = 12) +
  theme(panel.border = element_rect(color = "black",
                                    fill = NA, 
                                    linewidth = 0.8),
        #🔥 THIS is the key (instead of geom_hline)
        panel.grid.major.y = element_line(
          color = "grey80",
          linetype = "dashed",
          linewidth = 0.5),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        strip.background = element_rect(fill = "white", color = "black"),
        strip.text = element_text(face = "italic", size = 9),
        axis.text = element_text(color = "black"),
        axis.title = element_text(face = "bold"),
        legend.title = element_blank(),
        legend.position = "top",
        plot.title = element_text(hjust = 0.5, face = "bold"))

print(p)

#-----might use stacked bar/heatmap from MicrobiomeStat:: package
#https://www.microbiomestat.wiki/longitudinal-analysis/taxonomic-timelines-taxa-analysis-in-longitudinal-studies
#-------------------------------
ggsave(filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/5.Differential_Analysis_Overall/D04_AZM_species_errorbar-overall.png",
       plot = p,width = 14,height = 8,dpi = 600)


#-----------------------------------------------------------------------------------
#==============================
# HEADER PLOT for DAY 180
#==============================
header_plot_180 <- ggplot() +
                   annotate("text",x = -1.1,y = 0.5,label = "Placebo",fontface = "bold",size = 5) +
                   annotate("text",x = 1.1,y = 0.5,label = "Azithromycin",fontface = "bold",size = 5) +
                   xlim(-2.0, 2.0) +
                   ylim(0, 1) +
                   theme_void()

#==============================
# MAIN PLOT DAY 180
#==============================
main_plot_180 <- ggplot(D180_plot,aes(x = reorder(Differential_Taxa, LDA_score),
                                      y = LDA_score,fill = -log10(pvalue))) +
                 geom_col(width = 0.72,color = "black",linewidth = 0.3)+
                 coord_flip() +
                 #geom_hline(yintercept = 0,linewidth = 1)+
                 #geom_hline(yintercept = c(-2, 2),linetype = "dotted",color = "grey40",linewidth = 0.6) +
                 scale_fill_gradient(low = "#FEE8C8",
                      high = "#B30000",
                      name = expression(-log[10](p))) +
                 scale_y_continuous(limits = c(-2.35, 2.1),
                     breaks = seq(-2, 2, 1),
                     expand = expansion(mult = c(0.02, 0.02))) +
                 labs(x = NULL,y = "LDA Score") +
                 theme_classic(base_size = 15) +
                 theme(axis.text.y = element_text(
                 face = "italic",size = 11),
                 axis.text.x = element_text(size = 11),
                 axis.title.x = element_text(face = "bold",size = 15),
                 legend.title = element_text(face = "bold"),
                 panel.border = element_rect(color = "black",
                                fill = NA,
                                linewidth = 0.8))

#==============================
# COMBINE 180
#==============================
final_plot_180 <- header_plot_180 / main_plot_180 +plot_layout(heights = c(0.7, 8))
#==============================
# ADD TITLE 180
#==============================
Final_LEFSE_Plot_180 <- final_plot_180 +
                        plot_annotation(title = "LEfSe Biomarkers at D180",
                        theme = theme(plot.title = element_text(
                        hjust = 0.7,face = "bold",size = 22,
                        margin = margin(b = 10))))
#==============================
# SHOW PLOT 180
#==============================
Final_LEFSE_Plot_180
#==============================
# SAVE 180
#==============================
ggsave(filename = "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/5.Differential_Analysis_Overall/LEFSE_D180_Overall.png",
       plot = Final_LEFSE_Plot_180,width = 8,height = 8,dpi = 800)

#-------------------------------------------------------------------------------------------------------------

ip <- as.data.frame(installed.packages(priority = "NA",
                                       fields = c("RemoteType", "RemoteUsername", "RemoteRepo")),
                    stringsAsFactors = FALSE)

gh     <- ip[!is.na(ip$RemoteType) & ip$RemoteType == "github", ]
github <- paste0(gh$RemoteUsername, "/", gh$RemoteRepo)
others <- setdiff(ip$Package, gh$Package)   # CRAN + Bioconductor

saveRDS(list(others = others, github = github, R = R.version.string),
        "my_R_packages.rds")

#-----------------------------------------------