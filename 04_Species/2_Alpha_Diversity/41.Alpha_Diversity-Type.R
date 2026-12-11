#------------------- Set Directory------------------------------------------------
setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species")
getwd()
#-----------------load packages----------------------------------------------------
library(dplyr)
library(scales)
library(grid)
library(stringr)
library(tibble)
library(phyloseq)
library(vegan)
library(ggplot2)
library(ggpubr)
library(rstatix)

Alpha_merged_Meta <-read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Alpha_merged_Meta_estimate_richness.csv", check.names =F)
#-------------------------------------------------------------------------
#-------------------------------------------------------------------------
summary(Alpha_merged_Meta$Observed)
summary(Alpha_merged_Meta$Chao1)
#=========================================================================
#------------------------ Richness----------------------------------------
# Ensure correct factor order
Alpha_merged_Meta$Treatmentcode <- factor(Alpha_merged_Meta$Treatmentcode,levels = c("Placebo", "Azithromycin"))
Alpha_merged_Meta$TP <- factor(Alpha_merged_Meta$TP,levels = c("D-01", "D-04", "D-180"))
# ---------------------------------------------------------------------
# Statistical test
# ---------------------------------------------------------------------
library(rstatix)
stat.test_Shannon<- Alpha_merged_Meta %>%group_by(TP)%>%
                    wilcox_test(Shannon ~ Treatmentcode) %>%
                    adjust_pvalue(method = "BH") %>%
                    add_significance()%>%
                    add_xy_position(x = "Treatmentcode")

#-------------------------------------------------------------------------------

plot_Shannon <- ggplot(
                Alpha_merged_Meta,
                aes(x = Treatmentcode, 
                    y = Shannon, 
                    fill = Treatmentcode)) +
                geom_jitter(aes(fill = Treatmentcode),
                color = "black",width = 0.15,size = 1.8,
                alpha = 0.85,shape = 21,stroke = 0.4) +
                geom_boxplot(width = 0.55,outlier.shape = NA,
                color = "black",alpha = 0.5) +                         # ← transparent so jitter shows through
                facet_wrap(~TP, nrow = 1) +
                scale_fill_manual(values = c("Placebo" = "#648FFF",
                "Azithromycin" = "#EE6AA7"))+stat_pvalue_manual(
                stat.test_Shannon, label = "p.adj.signif",
                tip.length = 0.01,hide.ns = FALSE,size = 5) +
                labs(title = "Shannon",x= NULL,y= "Shannon Index") +
                theme_bw(base_size = 12) +                                        # ← reduced from 16
                theme(panel.spacing = unit(0.6, "lines"),
                axis.text.x  = element_text(angle = 45, hjust = 1, size = 10),  # ← explicit size
                axis.text.y  = element_text(size = 10),
                axis.title   = element_text(size = 11),
                strip.background = element_rect(fill = "grey90", color = "black"),
                strip.text       = element_text(face = "bold", size = 11),
                plot.title       = element_text(hjust = 0.5, face = "bold", size = 12), # ← smaller title
                legend.position  = "none",
                panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
                panel.grid.minor = element_line(color = "grey92", linewidth = 0.2))



plot_Shannon
#------------------------------------------------------------------------------
dir.create("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis")
library(ggpubr)
ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/1.Alpha_Diversity_Overall/alpha_diversity_plot_Shannon.png", plot = plot_Shannon,width = 7.8,height = 7.8,dpi = 800)
summary(Alpha_merged_Meta$Shannon)
#_---------------------------------Simpson---------------------------------------
# Observed Statistical test
# -------------------------------------------------------------------------------
stat.test_Simpson <- Alpha_merged_Meta %>%group_by(TP)%>%
                     wilcox_test(Simpson ~ Treatmentcode) %>%
                     adjust_pvalue(method = "BH") %>%
                     add_significance()%>%
                     add_xy_position(x = "Treatmentcode")

#---------------------------------------------------------------------------------------------
plot_Simpson <- ggplot(
                Alpha_merged_Meta,
                aes(x = Treatmentcode, 
                    y = Simpson, 
                    fill = Treatmentcode)) +
                geom_jitter(
                aes(fill = Treatmentcode),
                color = "black",width = 0.15,
                size = 1.8,alpha = 0.85,
                shape = 21,stroke = 0.4) +
                geom_boxplot(width = 0.55,
                outlier.shape = NA,
                color = "black",alpha = 0.5) +  # ← transparent so jitter shows through
                facet_wrap(~TP, nrow = 1) +
                scale_fill_manual(values = c(
                  "Placebo"      = "#648FFF",
                  "Azithromycin" = "#EE6AA7"))+
                stat_pvalue_manual(
                stat.test_Simpson,
                label      = "p.adj.signif",
                tip.length = 0.01,
                hide.ns    = FALSE,
                size       = 5) +
                labs(title = "Simpson",x = NULL,y = "Simpson Index") +
                theme_bw(base_size = 12) +                                        # ← reduced from 16
                theme(panel.spacing       = unit(0.6, "lines"),
                axis.text.x         = element_text(angle = 45, hjust = 1, size = 10),  # ← explicit size
                axis.text.y         = element_text(size = 10),
                axis.title          = element_text(size = 11),
                strip.background    = element_rect(fill = "grey90", color = "black"),
                strip.text          = element_text(face = "bold", size = 11),
                plot.title          = element_text(hjust = 0.5, face = "bold", size = 12), # ← smaller title
                legend.position     = "none",
                panel.grid.major    = element_line(color = "grey85", linewidth = 0.4),
                panel.grid.minor    = element_line(color = "grey92", linewidth = 0.2))
 

plot_Simpson
#------------------------------------------------------------------------------
ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/1.Alpha_Diversity_Overall/alpha_diversity_plot_Simpson.png", plot = plot_Simpson,width = 7.8,height = 7.8,dpi = 800)
#_---------------------------------InvSimpson---------------------------------------

# Observed Statistical test
# -----------------------------
stat.test_InvSimpson <- Alpha_merged_Meta %>%group_by(TP)%>%wilcox_test(InvSimpson ~ Treatmentcode) %>%
  adjust_pvalue(method = "BH") %>%add_significance()%>%add_xy_position(x = "Treatmentcode")

# Plot
#---------------------------------------------------------------------------------

plot_InvSimpson <- ggplot(Alpha_merged_Meta,
                  aes(x = Treatmentcode, y = InvSimpson, fill = Treatmentcode)) +
                  geom_jitter(aes(fill = Treatmentcode),
                  color = "black",
                  width = 0.15,
                  size = 1.8,
                  alpha = 0.85,
                  shape = 21,
                  stroke = 0.4) +
                  geom_boxplot(width = 0.55,
                  outlier.shape = NA,
                  color = "black",
                  alpha = 0.5) +                         # ← transparent so jitter shows through
                  facet_wrap(~TP, nrow = 1) +
                  scale_fill_manual(values = c("Placebo"= "#648FFF","Azithromycin" = "#EE6AA7"))+
                  stat_pvalue_manual(
                  stat.test_InvSimpson,
                  label      = "p.adj.signif",
                  tip.length = 0.01,
                  hide.ns    = FALSE,
                  size       = 5) +
                 labs(title = "InvSimpson",x = NULL,y = "InvSimpson Index")  +
                 theme_bw(base_size = 12) +                                        # ← reduced from 16
                 theme(panel.spacing       = unit(0.6, "lines"),
                 axis.text.x         = element_text(angle = 45, hjust = 1, size = 10),  # ← explicit size
                 axis.text.y         = element_text(size = 10),
                 axis.title          = element_text(size = 11),
                 strip.background    = element_rect(fill = "grey90", color = "black"),
                 strip.text          = element_text(face = "bold", size = 11),
                 plot.title          = element_text(hjust = 0.5, face = "bold", size = 12), # ← smaller title
                 legend.position     = "none",
                 panel.grid.major    = element_line(color = "grey85", linewidth = 0.4),
                 panel.grid.minor    = element_line(color = "grey92", linewidth = 0.2))


plot_InvSimpson
#------------------------------------------------------------------------------------------------------------------------------------------------------------------------------
ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/1.Alpha_Diversity_Overall/alpha_diversity_plot_InvSimpson.png", plot = plot_InvSimpson,width = 7.8,height = 7.8,dpi = 800)
#-------------------------------------------------The End----------------------------------------------------------------------------------------------------------------------





All_Alpha_D_Plot<-plot_Shannon+plot_Simpson+plot_InvSimpson 
ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/1.Alpha_Diversity_Overall/alpha_diversity_plot_All_Metrics.png", plot = All_Alpha_D_Plot,width = 16,height = 8,dpi = 800)

#------------------------------------------------------------------------------------
#--------Catagorization of alpha diversity across timepoint and type of household------------------------
#===========================================================================
Alpha_merged_Meta <-read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Alpha_merged_Meta_estimate_richness.csv", check.names =F)
Alpha_merged_Meta$Type <- factor(Alpha_merged_Meta$Type,levels = c("Unique", "Multiple"))
Alpha_merged_Meta$Treatmentcode <- factor(Alpha_merged_Meta$Treatmentcode,levels = c("Placebo", "Azithromycin"))

#===============================================================

#===========================================================================
# stratified plot ( single vs multiple), Placebo vs AZM within
#===========================================================================
stat.test_Shannon_type <- Alpha_merged_Meta %>%
  group_by(TP, Type) %>%
  wilcox_test(Shannon ~ Treatmentcode) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance() %>%
  add_xy_position(x = "Treatmentcode")

plot_Shannon_type <- ggplot(Alpha_merged_Meta,
  aes(x = Treatmentcode, y = Shannon, fill = Treatmentcode)) +
  geom_jitter(color = "black", width = 0.15, size = 1.6, alpha = 0.8, shape = 21, stroke = 0.4) +
  geom_boxplot(width = 0.55, outlier.shape = NA, color = "black", alpha = 0.5) +
  facet_grid(Type ~ TP) +                       # rows = Unique/Multiple, columns = TP
  scale_fill_manual(values = c("Placebo" = "#648FFF", "Azithromycin" = "#EE6AA7")) +
  stat_pvalue_manual(stat.test_Shannon_type, label = "p.adj.signif",
                     tip.length = 0.01, hide.ns = FALSE, size = 3.5, bracket.size = 0.3) +
scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))  +
  labs(title = "Shannon diversity (Placebo vs Azithromycin)",
       x = NULL, y = "Shannon Index") +
  theme_bw(base_size = 12) +
  theme(
    panel.spacing    = unit(0.6, "lines"),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 9),
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text       = element_text(face = "bold", size = 10),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 12),
    legend.position  = "none"
  )

print(plot_Shannon_type)
ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/1.Alpha_Diversity_Overall/alpha_Shannon_by_Type_stratified.png",
       plot_Shannon_type, width = 6.5, height = 7, dpi = 800)


#------------------------------------------------------------
#===========================================================================
# Simpson — stratified by Type (Unique vs Multiple)
#===========================================================================
stat.test_Simpson_type <- Alpha_merged_Meta %>%
  group_by(TP, Type) %>%
  wilcox_test(Simpson ~ Treatmentcode) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance() %>%
  add_xy_position(x = "Treatmentcode")

plot_Simpson_type <- ggplot(
  Alpha_merged_Meta,
  aes(x = Treatmentcode, y = Simpson, fill = Treatmentcode)
) +
  geom_jitter(color = "black", width = 0.15, size = 1.6, alpha = 0.8, shape = 21, stroke = 0.4) +
  geom_boxplot(width = 0.55, outlier.shape = NA, color = "black", alpha = 0.5) +
  facet_grid(Type ~ TP) +                       # rows = Unique/Multiple, columns = TP
  scale_fill_manual(values = c("Placebo" = "#648FFF", "Azithromycin" = "#EE6AA7")) +
  stat_pvalue_manual(stat.test_Simpson_type, label = "p.adj.signif",
                     tip.length = 0.01, hide.ns = FALSE, size = 3.5, bracket.size = 0.3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))  +
  labs(title = "Simpson diversity (Placebo vs Azithromycin)",
       x = NULL, y = "Simpson Index") +
  theme_bw(base_size = 12) +
  theme(
    panel.spacing    = unit(0.6, "lines"),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 9),
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text       = element_text(face = "bold", size = 10),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 12),
    legend.position  = "none"
  )

print(plot_Simpson_type)
ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/1.Alpha_Diversity_Overall/alpha_Simpson_by_Type_stratified.png",plot_Simpson_type, width = 6.5, height = 7, dpi = 800)


#===========================================================================
# InvSimpson — stratified by Type (Unique vs Multiple)
#===========================================================================
stat.test_InvSimpson_type <- Alpha_merged_Meta %>%
  group_by(TP, Type) %>%
  wilcox_test(InvSimpson ~ Treatmentcode) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance() %>%
  add_xy_position(x = "Treatmentcode")


plot_InvSimpson_type <- ggplot(
  Alpha_merged_Meta,
  aes(x = Treatmentcode, y = InvSimpson, fill = Treatmentcode)
) +
  geom_jitter(color = "black", width = 0.15, size = 1.6, alpha = 0.8, shape = 21, stroke = 0.4) +
  geom_boxplot(width = 0.55, outlier.shape = NA, color = "black", alpha = 0.5) +
  facet_grid(Type ~ TP) +                       # rows = Unique/Multiple, columns = TP
  scale_fill_manual(values = c("Placebo" = "#648FFF", "Azithromycin" = "#EE6AA7")) +
  stat_pvalue_manual(stat.test_InvSimpson_type, label = "p.adj.signif",
                     tip.length = 0.01, hide.ns = FALSE, size = 3.5, bracket.size = 0.3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))  +
  labs(title = "InvSimpson diversity (Placebo vs Azithromycin)",
       x = NULL, y = "Simpson Index") +
  theme_bw(base_size = 12) +
  theme(
    panel.spacing    = unit(0.6, "lines"),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 9),
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text       = element_text(face = "bold", size = 10),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 12),
    legend.position  = "none")

print(plot_InvSimpson_type)
ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/1.Alpha_Diversity_Overall/alpha_InvSimpson_by_Type_stratified.png",
       plot_InvSimpson_type, width = 6.5, height = 7, dpi = 800)
#-----------------------------------------------------------------------------------#

#-------------------------2nd Type ( placebo and Azm )-------------
#===========================================================================
# Alpha diversity plots
#   x-axis  = Type (Unique vs Multiple)
#   facets  = Treatmentcode (rows) x TP (columns)
#   test    = Wilcoxon, Unique vs Multiple, within each TP x Treatmentcode cell
#===========================================================================

out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/1.Alpha_Diversity_Overall"
#-----------------------------------------------------------------------------------#
#===========================================================================
# x-axis = Type (Unique vs Multiple), facet_grid(Treatmentcode ~ TP)
#===========================================================================


#===========================================================================
# Shannon
#===========================================================================
stat.test_Shannon_by_treatment <- Alpha_merged_Meta %>%
  group_by(TP, Treatmentcode) %>%
  wilcox_test(Shannon ~ Type) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance() %>%
  add_xy_position(x = "Type")

plot_Shannon_by_treatment <- ggplot(Alpha_merged_Meta,
                              aes(x = Type, y = Shannon, fill = Type)) +
  geom_jitter(color = "black", width = 0.15, size = 1.6, alpha = 0.8, shape = 21, stroke = 0.4) +
  geom_boxplot(width = 0.55, outlier.shape = NA, color = "black", alpha = 0.5) +
  facet_grid(Treatmentcode ~ TP) +              # rows = arm, columns = TP
  scale_fill_manual(values = c("Unique" = "#785EF0", "Multiple" = "#FFB000")) +
  stat_pvalue_manual(stat.test_Shannon_by_treatment, label = "p.adj.signif",
                     tip.length = 0.01, hide.ns = FALSE, size = 3.5, bracket.size = 0.3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))  +
  labs(title = "Shannon diversity (Unique vs Multiple)",
       x = NULL, y = "Shannon Index") +
  theme_bw(base_size = 12) +
  theme(
    panel.spacing    = unit(0.6, "lines"),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 9),
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text       = element_text(face = "bold", size = 10),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 12),
    legend.position  = "none"
  )

print(plot_Shannon_by_treatment)
ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/1.Alpha_Diversity_Overall/alpha_Shannon_by_Type_facetTreatment.png",
       plot_Shannon_by_treatment, width = 6.5, height = 7, dpi = 800)


#===========================================================================
# Simpson
#===========================================================================
stat.test_Simpson_by_treatment <- Alpha_merged_Meta %>%
  group_by(TP, Treatmentcode) %>%
  wilcox_test(Simpson ~ Type) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance() %>%
  add_xy_position(x = "Type")

plot_Simpson_by_treatment <- ggplot(Alpha_merged_Meta,
                              aes(x = Type, y = Simpson, fill = Type)) +
  geom_jitter(color = "black", width = 0.15, size = 1.6, alpha = 0.8, shape = 21, stroke = 0.4) +
  geom_boxplot(width = 0.55, outlier.shape = NA, color = "black", alpha = 0.5) +
  facet_grid(Treatmentcode ~ TP) +
  scale_fill_manual(values = c("Unique" = "#785EF0", "Multiple" = "#FFB000")) +
  stat_pvalue_manual(stat.test_Simpson_by_treatment, label = "p.adj.signif",
                     tip.length = 0.01, hide.ns = FALSE, size = 3.5, bracket.size = 0.3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))  +
  labs(title = "Simpson diversity (Unique vs Multiple)",
       x = NULL, y = "Simpson Index") +
  theme_bw(base_size = 12) +
  theme(
    panel.spacing    = unit(0.6, "lines"),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 9),
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text       = element_text(face = "bold", size = 10),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 12),
    legend.position  = "none"
  )

print(plot_Simpson_by_treatment)

ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/1.Alpha_Diversity_Overall/alpha_Simpson_by_Type_facetTreatment.png",
       plot_Simpson_by_treatment, width = 6.5, height = 7, dpi = 800)


#===========================================================================
# InvSimpson
#===========================================================================
stat.test_InvSimpson_by_treatment <- Alpha_merged_Meta %>%
  group_by(TP, Treatmentcode) %>%
  wilcox_test(InvSimpson ~ Type) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance() %>%
  add_xy_position(x = "Type")

plot_InvSimpson_by_treatment <- ggplot(Alpha_merged_Meta,
                                 aes(x = Type, y = InvSimpson, fill = Type)) +
  geom_jitter(color = "black", width = 0.15, size = 1.6, alpha = 0.8, shape = 21, stroke = 0.4) +
  geom_boxplot(width = 0.55, outlier.shape = NA, color = "black", alpha = 0.5) +
  facet_grid(Treatmentcode ~ TP) +
  scale_fill_manual(values = c("Unique" = "#785EF0", "Multiple" = "#FFB000")) +
  stat_pvalue_manual(stat.test_InvSimpson_by_treatment, label = "p.adj.signif",
                     tip.length = 0.01, hide.ns = FALSE, size = 3.5, bracket.size = 0.3) +
  scale_y_continuous(expand = expansion(mult = c(0.05, 0.15)))  +
  labs(title = "InvSimpson diversity (Unique vs Multiple)",
       x = NULL, y = "Inverse Simpson Index") +
  theme_bw(base_size = 12) +
  theme(
    panel.spacing    = unit(0.6, "lines"),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 9),
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text       = element_text(face = "bold", size = 10),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 12),
    legend.position  = "none"
  )

print(plot_InvSimpson_by_treatment)
ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Species_Analysis/1.Alpha_Diversity_Overall/alpha_InvSimpson_by_Type_facetTreatment.png",
       plot_InvSimpson_by_treatment, width = 6.5, height = 7, dpi = 800)
#-----------------------------------------------------------------------------------#

#-----------------------------------------------------------------------------------#
