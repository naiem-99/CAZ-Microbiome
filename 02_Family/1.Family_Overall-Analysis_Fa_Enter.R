#------------------- Set Directory------------------------------------------------
setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Family")
#-----------------load packages----------------------------------------------------
#-----------------------------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(scales)
library(grid)
library(stringr)
library(tibble)
library(tidyr)
library(phyloseq)
#-----------------------------------------------------------------------------
list.files()
rm(list = ls());gc()
#dev.off()
Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv",check.names = F)

#=============================Overall Analysis(without considering the age) ======================================================
#--------------------------------Starked barplot -----------------------------------------------------

Caz_Family <-read.csv(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/family_Bacteria_matrix.csv",
  check.names = FALSE) %>%
  select(-taxonomy_id, -taxonomy_lvl, -contains(".bracken_frac")) %>%
  rename_with(~ gsub("\\.bracken_num", "", .))%>%column_to_rownames("name") %>%   
  t() %>%                          # transpose
  as.data.frame() %>%              # matrix → data.frame
  rownames_to_column("SampleID") %>%
  mutate(SampleID = str_replace(SampleID,"(DS-)(\\d+)$",function(x) {
    prefix <- str_match(x, "(DS-)")[,2]
    num    <- str_match(x, "(\\d+)$")[,2]
    paste0(prefix, str_pad(num, width = 4, pad = "0"))}))


dim(Caz_Family)

#jUST CHECK whether the filteration worked or not

Caz_Family_1 <- Caz_Family %>%column_to_rownames("SampleID") %>%t() %>%as.data.frame() %>%rownames_to_column("name") 
Caz_Family2 <-read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/1.Analysis_Output_Data_All/family_abundance_matrix.csv",check.names = FALSE)
unwanted_family <- Caz_Family2%>%anti_join(Caz_Family_1, by="name") %>%select(name)

write.csv(unwanted_family,"/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam/unwanted_family.csv",row.names = F)
#-----------------------------------------------------------------------------------------------------

#------------------------------------------------------------------------------------------------------
dir.create("/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam")
write.csv(Caz_Family,"/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam/Caz_Family_processed.csv",row.names = F)
Merged_Family <- Merged_Meta%>%left_join(Caz_Family , by = "SampleID")
dim(Merged_Family)
write.csv(Merged_Family,"/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam/Caz_Family_merged.csv",row.names = F)
#------------------------------------------------------------------------------------------------------
#--------------------------------Merge the data--------------------------------------------------------
Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv",check.names = F)
dim(Merged_Meta)
#-- the phyloseq require the matrix file ( abundence)
Abundence_Matrix_Family <- Caz_Family %>%dplyr::filter(SampleID %in% Merged_Family$SampleID) %>%column_to_rownames("SampleID") %>%data.matrix()
dim(Abundence_Matrix_Family)
Merged_Meta_req_Family <- Merged_Meta %>% filter(SampleID!="12204-DS-0009")%>%column_to_rownames("SampleID")
dim(Merged_Meta_req_Family)
#----------------------------------------------------------------------------------------------------------
dim(Caz_Family)
#--------------------- Build  phyloseq object from family abundence file ---------------------------------
#----------------------------------------------------------------------------------------------------------
#======================================= Build Phyloseq---------------------------------------
# as the phyloseq require the matrix file ( abundence)
# ---------------------IMPORTANT FIX ---------------------------------------------------
# ===============================------------------------------------------------------
OTU_Family <- otu_table(Abundence_Matrix_Family, taxa_are_rows = FALSE)
META_Family <- sample_data(Merged_Meta_req_Family)
# ===============================
# MATCH SAMPLE ORDER (CRITICAL)--------------------------------------------------------
#----- ------------------option 3 ------------------------------------------------------
Abundence_Matrix_Family <- Abundence_Matrix_Family[rownames(META_Family), , drop = FALSE]
# rebuild after matching----------------------------------------------------------------
OTU_Family <- otu_table(Abundence_Matrix_Family, taxa_are_rows = FALSE)
# ===============================
# --------------BUILD PHYLOSEQ-------------------------------------------------------
# ===============================
tax_family <- data.frame(Family = colnames(Abundence_Matrix_Family))
rownames(tax_family) <- colnames(Abundence_Matrix_Family)
tax_family <- tax_table(as.matrix(tax_family))
Physeq_family <- phyloseq(OTU_Family, META_Family, tax_family)

#----------------------------Filteration--------------------------------------------------
Physeq_family <- prune_samples(sample_sums(Physeq_family) > 0, Physeq_family)
Physeq_family <- prune_taxa(taxa_sums(Physeq_family)>0, Physeq_family)
saveRDS(Physeq_family,"/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam/Physeq_family.rds")
Physeq_family <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam/Physeq_family.rds")
#To relative abundence
Physeq_rel_family <- transform_sample_counts(Physeq_family,function(x) x / sum(x))

#-------------------------------------------------------------------------------------------'

family_colors <- c(
  "Bifidobacteriaceae"   = "#8DD3C7",
  "Oscillospiraceae"     = "#FFFFB3",
  "Prevotellaceae"       = "#BEBADA",
  "Lachnospiraceae"      = "#FB8072",
  "Coriobacteriaceae"    = "#80B1D3",
  "Corynebacteriaceae"   = "#FDB462",
  "Enterobacteriaceae"   = "#B3DE69",
  "Peptoniphilaceae"     = "#FCCDE5",
  "Lactobacillaceae"     = "#D9D9D9",
  "Streptococcaceae"     = "#BC80BD",
  "Others"               = "#CCEBC5"
)
#----------------
topN = 10# all others will be grouped in "Others"

topfamily <- Physeq_rel_family %>%  psmelt %>% group_by(Family) %>% summarise(Abundance=sum(Abundance))%>%
           arrange(desc(Abundance)) %>% mutate(aggFamily=as.factor(case_when(
           row_number()<=topN~Family, row_number()>topN~'Others'))) %>% 
           dplyr::select(-Abundance) %>%head(n=topN+1)

topfamily

### CREATE an object that will be fed into ggplot
plotData_family <- Physeq_rel_family %>%
               psmelt %>%inner_join(.,topfamily, by="Family") %>%
               aggregate(Abundance~TP+aggFamily+Treatmentcode,data=., FUN=mean)%>%
               mutate(Treatmentcode=factor(Treatmentcode,
                                           levels=c("Placebo",
                                                    "Azithromycin")))%>%
               rename(Family=aggFamily)

plotData_family$Family <- factor(plotData_family$Family,levels = plotData_family %>%group_by(Family) %>%
                                   summarise(total = sum(Abundance)) %>%
                                   arrange(desc(total)) %>%pull(Family))



# Preserved color mapping from RColorBrewer Set3 (top 10 + Others)
family_colors <- c(
  "Bifidobacteriaceae"   = "#8DD3C7",
  "Oscillospiraceae"     = "#FFFFB3",
  "Prevotellaceae"       = "#BEBADA",
  "Lachnospiraceae"      = "#FB8072",
  "Coriobacteriaceae"    = "#80B1D3",
  "Corynebacteriaceae"   = "#FDB462",
  "Enterobacteriaceae"   = "#B3DE69",
  "Peptoniphilaceae"     = "#FCCDE5",
  "Lactobacillaceae"     = "#D9D9D9",
  "Streptococcaceae"     = "#BC80BD",
  "Others"               = "#CCEBC5"
)


Family_stacked_bar <- ggplot(plotData_family,aes(x = Treatmentcode, y = Abundance, fill = Family)) +
  geom_bar(stat = "identity",position = "fill",width = 0.9,color = "black",size = 0.1) +
  facet_grid(~TP, scales = "fixed", space = "fixed") +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1),expand = c(0, 0)) +
  scale_x_discrete(expand = c(0, 0)) +
  #scale_fill_brewer(palette = "Set3") +
  scale_fill_manual(values = family_colors)+
  labs(title = "Family-Level Microbial Composition (Overall)",
       x = "",
       y = "Relative Abundance (%)",
       fill = "Family") +
  theme_classic(base_size = 14) +
  theme(panel.spacing.x = unit(0.4, "lines"),  # 🔥 controls gap between facets
        axis.text.x = element_text(angle = 45, hjust = 1),
        strip.background = element_rect(fill = "grey90", color = NA),
        strip.text = element_text(face = "bold"),
        plot.title = element_text(hjust = 0.5, face = "bold"),
        legend.position = "right",
        legend.title = element_text(face = "bold"))
#------------------------------------------------------------------------------
Family_stacked_bar
dir.create("/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/1.Family_Analysis")
ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/1.Family_Analysis/Family_stacked_bar_Overall.png", plot = Family_stacked_bar,width = 8.5,height = 8,dpi=800)
 



#
#WE can use it 
df_long <- phy_to_ldf(Physeq_family, transform.counts = "compositional")


#------------------------------------ 1st way enterbacter ----------- 

library(dplyr)


#https://web.stanford.edu/class/bios221/Pune/Labs/Lab_phyloseq/Phyloseq_Lab.html

Relative_Ab_Enter <- Physeq_rel_family %>%psmelt() %>%filter(Family == "Enterobacteriaceae") %>%mutate(Treatmentcode = factor(Treatmentcode,levels = c("Placebo","Azithromycin")))
Relative_Ab_Enter$Treatmentcode <- factor(Relative_Ab_Enter$Treatmentcode,levels = c("Placebo", "Azithromycin"))
Relative_Ab_Enter$TP <- factor(Relative_Ab_Enter$TP,levels = c("D-01", "D-04", "D-180"))

shapiro.test(Relative_Ab_Enter$Abundance)
library(ggpubr)
library(dplyr)
library(rstatix)
library(ggplot2)
# Load packages
stat.tes_RA <- Relative_Ab_Enter %>%group_by(TP) %>%wilcox_test(Abundance ~ Treatmentcode, paired = FALSE)%>%adjust_pvalue(method = "BH") %>%add_significance() %>%add_xy_position(x = "Treatmentcode")

Final_ploT_RA_En_over <- ggplot(
                         Relative_Ab_Enter,
                          aes(x = Treatmentcode, y = Abundance, 
                           fill = Treatmentcode)) +
                           geom_jitter(
                           aes(fill = Treatmentcode),
                           color = "black",
                           width = 0.15,
                           size = 1.8,
                           alpha = 0.85,
                           shape = 21,
                           stroke = 0.4) +
                           geom_boxplot(width = 0.6,
                                        outlier.shape = NA,
                                        color = "black",
                                        alpha = 0.5) +
                          facet_wrap(~TP, nrow = 1) +
                          scale_fill_manual(values = c("Placebo" = "#4DBBD5",
                               "Azithromycin" = "#DA70D6")) +
                          stat_pvalue_manual(stat.tes_RA, label = "p.adj.signif",
                          tip.length = 0.01, hide.ns = FALSE, size = 5) +
                          labs(x = "Treatment",
                          y = "Relative Abundance",
                          title = "Enterobacteriaceae Relative Abundance (Overall)") +
                          theme_bw(base_size = 12) +                                        # ← reduced from 16
                          theme(panel.spacing       = unit(0.6, "lines"),
                         axis.text.x         = element_text(angle = 45, hjust = 1, size = 10),  # ← explicit size
                         axis.text.y         = element_text(size = 10),
                         axis.title          = element_text(size = 11),
                         strip.background    = element_rect(fill = "grey90", color = "black"),
                         strip.text          = element_text(face = "bold", size = 11),
                         plot.title          = element_text(hjust = 0.5, face = "bold", size = 12), # ← smaller title
                         legend.position     = "top",
                         panel.grid.major    = element_line(color = "grey85", linewidth = 0.4),
                         panel.grid.minor    = element_line(color = "grey92", linewidth = 0.2))

Final_ploT_RA_En_over
ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/1.Family_Analysis/Final_ploT_RA_En_over.png", plot = Final_ploT_RA_En_over,width = 5.5,height = 6,dpi=800)



#----------------------#--- 2nd out lier removal------------------------

# 4. Group-wise outlier detection
#    TP × Treatmentcode
# ===============================

Relative_Ab_Enter_outlier_check <- Relative_Ab_Enter %>%
                                  group_by(TP, Treatmentcode) %>%
                                  mutate(Q1 = quantile(Abundance, 0.25, na.rm = TRUE),
                                  Q3 = quantile(Abundance, 0.75, na.rm = TRUE),
                                  IQR_value = IQR(Abundance, na.rm = TRUE),
                                  lower_limit = Q1 - 1.5 * IQR_value,
                                  upper_limit = Q3 + 1.5 * IQR_value,
    
                                # Important for microbiome zero-heavy data:
                                # If IQR = 0, do not automatically remove all non-zero values.
                                is_outlier = ifelse(IQR_value > 0,
                                Abundance < lower_limit | Abundance > upper_limit,
                                FALSE)) %>%ungroup()

# ===============================
# 5. Check how many outliers removed
# ===============================

outlier_summary <- Relative_Ab_Enter_outlier_check %>%
  group_by(TP, Treatmentcode) %>%summarise(total_n = n(),
    outlier_removed = sum(is_outlier, na.rm = TRUE),
    remaining_n = total_n - outlier_removed,
    .groups = "drop")

outlier_summary


Removed_outliers <- Relative_Ab_Enter_outlier_check %>%filter(is_outlier == TRUE)

Removed_outliers


# ===============================
# 6. Create cleaned dataset
# ===============================

Relative_Ab_Enter_no_outlier <- Relative_Ab_Enter_outlier_check %>%filter(is_outlier == FALSE) %>%
  select(-Q1, -Q3, -IQR_value,-lower_limit, -upper_limit,-is_outlier)


# ===============================
# 7. Wilcoxon test after outlier removal
# ===============================

stat_RA_clean <- Relative_Ab_Enter_no_outlier %>%
  group_by(TP) %>%
  wilcox_test(Abundance ~ Treatmentcode, paired = FALSE) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  add_xy_position(x = "Treatmentcode")

stat_RA_clean


# ===============================
# 8. Plot after outlier removal
# ===============================

Final_plot_RA_clean <- ggplot(
  Relative_Ab_Enter_no_outlier,
  aes(x = Treatmentcode, y = Abundance, fill = Treatmentcode)
) +
  geom_jitter(
    color = "black",
    width = 0.15,
    size = 1.8,
    alpha = 0.85,
    shape = 21,
    stroke = 0.4
  ) +
  geom_boxplot(
    width = 0.6,
    outlier.shape = NA,
    color = "black",
    alpha = 0.5,
    coef = Inf
  ) +
  facet_wrap(~TP, nrow = 1) +
  scale_fill_manual(values = c(
    "Placebo" = "#4DBBD5",
    "Azithromycin" = "#DA70D6"
  )) +
  stat_pvalue_manual(
    stat_RA_clean,
    label = "p.adj.signif",
    tip.length = 0.01,
    hide.ns = FALSE,
    size = 5
  ) +
  labs(
    x = "Treatment",
    y = "Relative Abundance",
    title = "Enterobacteriaceae Relative Abundance(Overall)"
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.spacing = unit(0.6, "lines"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y = element_text(size = 10),
    axis.title = element_text(size = 11),
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text = element_text(face = "bold", size = 11),
    plot.title = element_text(hjust = 0.5, face = "bold", size = 12),
    legend.position = "top",
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor = element_line(color = "grey92", linewidth = 0.2))


Final_plot_RA_clean
#coef = Inf

ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/1.Family_Analysis/Final_ploT_RA_En_over_no_out.png", plot = Final_plot_RA_clean,width = 5.5,height = 6,dpi=800)
dev.off()

#----------------------------------------------------------------------------------------


#----------- Alluvial plot------------------------------------
# ================================================================
# Family-Level Alluvial Plot — ALL samples
# No age group | No Type subsetting
# Fixed 10 families + Others using provided colour palette
# Facet: Placebo (top) | AZM (bottom) | strip on right
# ================================================================

library(phyloseq)
library(dplyr)
library(ggplot2)
library(ggalluvial)
library(scales)
library(tibble)

rm(list = ls()); gc()
set.seed(123)

# ── Load phyloseq ─────────────────────────────────────────────────
Physeq_family <- readRDS(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam/Physeq_family.rds")

# ── Output directory ──────────────────────────────────────────────
out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/1.Family_Analysis/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ================================================================
# STEP 1: Relative abundance — full dataset, no subsetting
# ================================================================
ps_ra <- transform_sample_counts(Physeq_family,
                                 function(x) x / sum(x))
ps_ra <- prune_taxa(taxa_sums(ps_ra) > 0, ps_ra)

# ================================================================
# STEP 2: Fixed family colours — exactly as provided
# ================================================================
family_colors <- c(
  "Bifidobacteriaceae"   = "#8DD3C7",
  "Oscillospiraceae"     = "#FFFFB3",
  "Prevotellaceae"       = "#BEBADA",
  "Lachnospiraceae"      = "#FB8072",
  "Coriobacteriaceae"    = "#80B1D3",
  "Corynebacteriaceae"   = "#FDB462",
  "Enterobacteriaceae"   = "#B3DE69",
  "Peptoniphilaceae"     = "#FCCDE5",
  "Lactobacillaceae"     = "#D9D9D9",
  "Streptococcaceae"     = "#BC80BD",
  "Others"               = "#CCEBC5"
)

target_families <- names(family_colors)[names(family_colors) != "Others"]

# ================================================================
# STEP 3: Map — keep target 10, collapse rest to Others
# ================================================================
family_map <- ps_ra %>%
  psmelt() %>%
  distinct(Family) %>%
  mutate(aggFamily = if_else(Family %in% target_families,
                             Family, "Others"))

# ================================================================
# STEP 4: Build plot data
# ================================================================
plot_df <- ps_ra %>%
  psmelt() %>%
  left_join(family_map, by = "Family") %>%
  group_by(TP, Treatmentcode, aggFamily) %>%
  summarise(Abundance = mean(Abundance), .groups = "drop") %>%
  group_by(TP, Treatmentcode) %>%
  mutate(Abundance = Abundance / sum(Abundance)) %>%
  ungroup() %>%
  rename(Family = aggFamily) %>%
  mutate(
    TP = factor(TP,
                levels = c("D-01",  "D-04",  "D-180"),
                labels = c("Day 1", "Day 4", "Day 180")),
    Treatmentcode = factor(Treatmentcode,
                           levels = c("Placebo", "Azithromycin"),
                           labels = c("Placebo", "AZM"))
  )

# ================================================================
# STEP 5: Family stack order — descending total abundance, Others last
# ================================================================
family_order <- plot_df %>%
  filter(Family != "Others") %>%
  group_by(Family) %>%
  summarise(total = sum(Abundance), .groups = "drop") %>%
  arrange(desc(total)) %>%
  pull(Family)

family_order <- c(family_order, "Others")

plot_df$Family <- factor(plot_df$Family, levels = family_order)

# ================================================================
# STEP 6: Alluvial plot
# ================================================================
p_alluvial <- ggplot(
  plot_df,
  aes(x        = TP,
      y        = Abundance,
      fill     = Family,
      alluvium = Family,
      stratum  = Family)) +
  
  geom_flow(
    aes.flow  = "forward",
    aes.bind  = "flows",
    alpha     = 0.40,
    linewidth = 0.10,
    color     = "white",
    na.rm     = TRUE) +
  
  geom_stratum(
    width     = 0.55,
    color     = "white",
    linewidth = 0.25,
    na.rm     = TRUE) +
  
  facet_wrap(~ Treatmentcode, ncol = 1, strip.position = "right") +
  
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))) +
  
  scale_x_discrete(
    expand = expansion(add = c(0.6, 0.6))) +
  
  scale_fill_manual(
    values = family_colors,
    breaks = family_order,
    name   = "Family") +
  
  labs(
    title = "Family-Level Relative Abundance (Overall)",
    x     = NULL,
    y     = "Relative Abundance") +
  
  theme_classic(base_size = 12) +
  theme(
    text             = element_text(family = "sans"),
    
    plot.title       = element_text(size   = 17,
                                    face   = "bold",
                                    hjust  = 0.5,
                                    margin = margin(b = 10)),
    
    strip.text       = element_text(face  = "bold",
                                    size  = 11.5,
                                    angle = 270,
                                    vjust = 0.5,
                                    hjust = 0.5),
    strip.background = element_rect(fill      = "#F0F0F0",
                                    color     = "#333333",
                                    linewidth = 0.8),
    strip.placement  = "outside",
    
    panel.border     = element_rect(color     = "#333333",
                                    fill      = NA,
                                    linewidth = 0.8),
    panel.background = element_rect(fill = "white"),
    plot.background  = element_rect(fill = "white", color = NA),
    
    axis.text.x      = element_text(size   = 12,
                                    color  = "#1A1A1A",
                                    face   = "bold",
                                    margin = margin(t = 5)),
    axis.text.y      = element_text(size  = 10,
                                    color = "#1A1A1A"),
    axis.title.y     = element_text(size   = 12,
                                    face   = "bold",
                                    margin = margin(r = 8)),
    axis.ticks       = element_line(color     = "#333333",
                                    linewidth = 0.4),
    axis.ticks.length = unit(2.5, "pt"),
    
    panel.spacing    = unit(0.8, "cm"),
    
    legend.position  = "right",
    legend.title     = element_text(face = "bold", size = 10.5),
    legend.text      = element_text(size = 9, face = "italic"),
    legend.key.size  = unit(4.5, "mm"),
    legend.key       = element_rect(color = "white", linewidth = 0.3),
    legend.spacing.y = unit(1, "mm"),
    legend.margin    = margin(l = 6),
    
    plot.margin      = margin(12, 10, 10, 10))

p_alluvial

# ================================================================
# STEP 7: Save
# ================================================================
ggsave(
  file.path(out_dir, "Family_alluvial_Overall.png"),
  plot   = p_alluvial,
  width  = 7.5,
  height = 8,
  dpi    = 900,
  bg     = "white")

ggsave(
  file.path(out_dir, "Family_alluvial_Overall.pdf"),
  plot   = p_alluvial,
  width  = 7.5,
  height = 8,
  bg     = "white")

cat("Saved: Family_alluvial_Overall.png / .pdf\n")
cat("In:   ", out_dir, "\n")
#----------------------------------------------
#2nd try

library(phyloseq)
library(dplyr)
library(ggplot2)
library(ggalluvial)
library(scales)
library(tibble)

rm(list = ls()); gc()
set.seed(123)
family_colors <- c(
  "Bifidobacteriaceae"   = "#8DD3C7",
  "Oscillospiraceae"     = "#FFFFB3",
  "Prevotellaceae"       = "#BEBADA",
  "Lachnospiraceae"      = "#FB8072",
  "Coriobacteriaceae"    = "#80B1D3",
  "Corynebacteriaceae"   = "#FDB462",
  "Enterobacteriaceae"   = "#B3DE69",
  "Peptoniphilaceae"     = "#FCCDE5",
  "Lactobacillaceae"     = "#D9D9D9",
  "Streptococcaceae"     = "#BC80BD",
  "Others"               = "#CCEBC5"
)
# ── Load phyloseq ─────────────────────────────────────────────────
Physeq_family <- readRDS(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam/Physeq_family.rds")

# ── Output directory ──────────────────────────────────────────────
out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/1.Family_Analysis/"
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

# ================================================================
# STEP 1: Relative abundance — full dataset, no subsetting
# ================================================================
ps_ra <- transform_sample_counts(Physeq_family,
                                 function(x) x / sum(x))
ps_ra <- prune_taxa(taxa_sums(ps_ra) > 0, ps_ra)

# ================================================================
# STEP 2: Data prep (was make_alluvial_data(ps_sub, topN = 10))
# ================================================================
top_fam <- ps_ra %>%
  psmelt() %>%
  group_by(Family) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  arrange(desc(Abundance)) %>%
  mutate(aggFamily = if_else(row_number() <= 10, as.character(Family), "Others")) %>%
  select(Family, aggFamily)

plot_data <- ps_ra %>%
  psmelt() %>%
  inner_join(top_fam, by = "Family") %>%
  group_by(TP, Treatmentcode, aggFamily) %>%
  summarise(Abundance = mean(Abundance), .groups = "drop") %>%
  group_by(TP, Treatmentcode) %>%
  mutate(Abundance = Abundance / sum(Abundance)) %>%
  ungroup() %>%
  rename(Family = aggFamily) %>%
  mutate(
    TP = factor(TP,
                levels = c("D-01", "D-04", "D-180"),
                labels = c("Day 1", "Day 4", "Day 180")),
    Treatmentcode = factor(Treatmentcode,
                           levels = c("Placebo", "Azithromycin"),
                           labels = c("Placebo", "AZM")))

# ================================================================
# STEP 3: Plot build (was make_alluvial_plot(plot_data, title))
# ================================================================
family_order <- plot_data %>%
  group_by(Family) %>%
  summarise(total = sum(Abundance), .groups = "drop") %>%
  arrange(desc(total)) %>%
  pull(Family)
family_order <- c(family_order[family_order != "Others"], "Others")

plot_data$Family <- factor(plot_data$Family, levels = family_order)

alluvial_overall <- ggplot(plot_data,
                           aes(x = TP, y = Abundance, fill = Family,
                               alluvium = Family, stratum = Family)) +
  geom_flow(
    aes.flow  = "forward",
    aes.bind  = "flows",
    alpha     = 0.40,
    linewidth = 0.10,
    color     = "white",
    na.rm     = TRUE) +
  geom_stratum(
    width     = 0.55,
    color     = "white",
    linewidth = 0.25,
    na.rm     = TRUE) +
  facet_wrap(~Treatmentcode, ncol = 1, strip.position = "right") +
  scale_y_continuous(
    limits = c(0, 1),
    breaks = seq(0, 1, 0.25),
    labels = percent_format(accuracy = 1),
    expand = expansion(mult = c(0, 0))) +
  scale_x_discrete(expand = expansion(add = c(0.6, 0.6))) +
  scale_fill_manual(values = family_colors,
                    breaks = family_order, name = "Family") +
  labs(x = NULL, y = "Relative Abundance",
       title = "Family Level Relative Abundance \u2014 Overall") +
  theme_classic(base_size = 12) +
  theme(
    plot.title        = element_text(size = 17, face = "bold",
                                     hjust = 0.5,
                                     margin = margin(b = 10)),
    strip.text        = element_text(face = "bold", size = 11.5,
                                     angle = 270,
                                     vjust = 0.5, hjust = 0.5),
    strip.background  = element_rect(fill = "#F0F0F0",
                                     color = "#333333",
                                     linewidth = 0.8),
    strip.placement   = "outside",
    panel.border      = element_rect(color = "#333333", fill = NA,
                                     linewidth = 0.8),
    panel.background  = element_rect(fill = "white"),
    plot.background   = element_rect(fill = "white", color = NA),
    axis.text.x       = element_text(size = 12, color = "#1A1A1A",
                                     face = "bold",
                                     margin = margin(t = 5)),
    axis.text.y       = element_text(size = 10, color = "#1A1A1A"),
    axis.title.y      = element_text(size = 12, face = "bold",
                                     margin = margin(r = 8)),
    axis.ticks        = element_line(color = "#333333",
                                     linewidth = 0.4),
    axis.ticks.length = unit(2.5, "pt"),
    panel.spacing     = unit(0.8, "cm"),
    legend.position   = "right",
    legend.title      = element_text(face = "bold", size = 10.5),
    legend.text       = element_text(size = 9, face = "italic"),
    legend.key.size   = unit(4.5, "mm"),
    legend.key        = element_rect(color = "white",
                                     linewidth = 0.3),
    legend.spacing.y  = unit(1, "mm"),
    legend.margin     = margin(l = 6),
    plot.margin       = margin(12, 10, 10, 10))

alluvial_overall

ggsave(file.path(out_dir, "Family_alluvial_overall.png"), plot = alluvial_overall, width = 7.5, height = 8, dpi = 900)
ggsave(file.path(out_dir, "Family_alluvial_overall.pdf"), plot = alluvial_overall, width = 7.5, height = 8)


#-----------------------------2ND TRY
#

