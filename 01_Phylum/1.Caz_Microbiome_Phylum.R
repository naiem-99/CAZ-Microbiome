#------------------- Set Directory------------------------------------------------
setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Phylum")
getwd()
#-----------------load packages----------------------------------------------------
library(dplyr)
library(ggplot2)
library(scales)
library(grid)
library(stringr)
library(tibble)
library(phyloseq)
#----------------------------------------------------------------------------------------------
list.files()
rm(list = ls());gc()
Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv",check.names = F)
dim(Merged_Meta)
#------------------------------ Phylum  Level Analysis (with age group)--------------------------
#---------------- Read The Data -----------------------------------------------------------------
Caz_Phylum <-read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/Phylum/phylum_Bacteria_matrix.csv", check.names = F) %>%
  select(-taxonomy_id, -taxonomy_lvl, -contains(".bracken_frac")) %>%
  rename_with(~ gsub("\\.bracken_num", "", .))%>%column_to_rownames("name") %>%   
  t() %>%                          # transpose
  as.data.frame() %>%              # matrix → data.frame
  rownames_to_column("SampleID") %>%
  mutate(SampleID = str_replace(SampleID,"(DS-)(\\d+)$",function(x) {
    prefix <- str_match(x, "(DS-)")[,2]
    num    <- str_match(x, "(\\d+)$")[,2]
    paste0(prefix, str_pad(num, width = 4, pad = "0"))}))

#---------------------------------------------------------------------------------------------
#Check the dimension of the data and save the file
dim(Caz_Phylum)
dir.create("/Users/mdnaiemhossain/4.Caz-Micro-v4/Phylum/Processed_File_Phy")
write.csv(Caz_Phylum,"/Users/mdnaiemhossain/4.Caz-Micro-v4/Phylum/Processed_File_Phy/Caz_Phylum_processed.csv",row.names = F)
#--------------------------------Merge the data--------------------------------------------------------
Merged_Phylum <- Merged_Meta%>%left_join(Caz_Phylum , by = "SampleID")
dim(Merged_Phylum)
write.csv(Merged_Phylum,"/Users/mdnaiemhossain/4.Caz-Micro-v4/Phylum/Processed_File_Phy/Caz_Phylum_merged.csv",row.names = F)

#--------------------- Build  phyloseq object from Phylum abundence file ---------------------
Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv",check.names = F)
dim(Merged_Meta)
#-- The phyloseq object require the matrix file ( abundence)
Abundence_Matrix_Phylum <- Caz_Phylum %>%dplyr::filter(SampleID %in% Merged_Phylum$SampleID) %>%column_to_rownames("SampleID") %>%data.matrix()
dim(Abundence_Matrix_Phylum)
#-------------------------As There was a error  while sequencing run of a sample---------------
Merged_Meta_req_Phylum <- Merged_Meta %>% filter(SampleID!="12204-DS-0009")%>%column_to_rownames("SampleID")
dim(Merged_Meta_req_Phylum)
# ===============================------------------------------------------------------
#OTU_Phylum <- otu_table(Abundence_Matrix_Phylum, taxa_are_rows = FALSE)
META_Phylum <- sample_data(Merged_Meta_req_Phylum)
# ===============================-----------------------------------------------------
# MATCH SAMPLE ORDER (CRITICAL)--------------------------------------------------------
Abundence_Matrix_Phylum <- Abundence_Matrix_Phylum[rownames(META_Phylum), , drop = FALSE]
# rebuild after matching----------------------------------------------------------------
OTU_Phylum <- otu_table(Abundence_Matrix_Phylum, taxa_are_rows = FALSE)
# ===================================================================================
# --------------BUILD PHYLOSEQ-------------------------------------------------------
# ===============================----------------------------------------------------
tax_Phylum <- data.frame(Phylum = colnames(Abundence_Matrix_Phylum))
rownames(tax_Phylum) <- colnames(Abundence_Matrix_Phylum)
tax_Phylum <- tax_table(as.matrix(tax_Phylum))
Physeq_Phylum <- phyloseq(OTU_Phylum, META_Phylum, tax_Phylum)
#----------------------------Filteration---------------------------------------------
Physeq_Phylum <- prune_samples(sample_sums(Physeq_Phylum) > 0, Physeq_Phylum)
Physeq_Phylum <- prune_taxa(taxa_sums(Physeq_Phylum)>0, Physeq_Phylum)
#--------- transforms absolute abundance data into relative abundance--------------
Physeq_rel_Phylum <- transform_sample_counts(Physeq_Phylum,function(x) x / sum(x))
#---------------------------------------------------------------------------------

topN = 10# all others will be grouped in "Others"

topPhylum  <- Physeq_rel_Phylum %>% 
              psmelt %>% group_by(Phylum) %>% 
              summarise(Abundance=sum(Abundance))%>%
              arrange(desc(Abundance)) %>% 
              mutate(aggPhylum=as.factor(case_when(
              row_number()<=topN~Phylum, row_number()>topN~'Others')))%>% 
              dplyr::select(-Abundance) %>%head(n=topN+1)

### CREATE an object that will be fed into ggplot
plotData_Phylum <- Physeq_rel_Phylum%>%
  psmelt %>%inner_join(.,topPhylum , by="Phylum") %>%
  aggregate(Abundance~TP+aggPhylum+Treatmentcode,data=., FUN=mean)%>%
  mutate(Treatmentcode=factor(Treatmentcode,levels=c("Placebo","Azithromycin")))%>%
  rename(Phylum =aggPhylum)

plotData_Phylum$Phylum <- factor(plotData_Phylum$Phylum ,levels = plotData_Phylum %>%group_by(Phylum) %>%summarise(total = sum(Abundance)) %>%arrange(desc(total)) %>%pull(Phylum))

# Preserved color mapping from RColorBrewer Set3 (top 10 + Others)
phylum_colors <- c(
  "Actinomycetota"          = "#8DD3C7",
  "Bacillota"               = "#FFFFB3",
  "Bacteroidota"            = "#BEBADA",
  "Pseudomonadota"          = "#FB8072",
  "Verrucomicrobiota"       = "#80B1D3",
  "Campylobacterota"        = "#FDB462",
  "Thermodesulfobacteriota" = "#B3DE69",
  "Spirochaetota"           = "#FCCDE5",
  "Fusobacteriota"          = "#D9D9D9",
  "Cyanobacteriota"         = "#BC80BD",
  "Others"                  = "#CCEBC5"
)
Phylum_stacked_bar <- ggplot(plotData_Phylum,aes(x = Treatmentcode, y = Abundance, fill = Phylum)) +
                      geom_bar(stat = "identity",position = "fill",width = 0.9,color = "black",size = 0.1) +
                      facet_grid(~TP, scales = "fixed", space = "fixed") +
                      scale_y_continuous(labels = scales::percent_format(accuracy = 1),expand = c(0, 0)) +
                      scale_x_discrete(expand = c(0, 0)) +
                      #scale_fill_brewer(palette = "Set3") +
                      scale_fill_manual(values = phylum_colors)+
                      labs(title = "Phylum-Level Microbial Composition (Overall)",
                      x = "",
                      y = "Relative Abundance (%)",
                      fill = "Phylum") +
                      theme_classic(base_size = 14) +
                      theme(panel.spacing.x = unit(0.4, "lines"),  # 🔥 controls gap between facets
                      axis.text.x = element_text(angle = 45, hjust = 1),
                      strip.background = element_rect(fill = "grey90", color = NA),
                      strip.text = element_text(face = "bold"),
                      plot.title = element_text(hjust = 0.5, face = "bold"),
                      legend.position = "right",
                      legend.title = element_text(face = "bold"))
#------------------------------------------------------------------------------
Phylum_stacked_bar

dir.create("/Users/mdnaiemhossain/4.Caz-Micro-v4/Phylum/1.Phylum_Analysis")


ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Phylum/1.Phylum_Analysis/Phylum_stacked_bar_Overall.png", plot = Phylum_stacked_bar,width = 8.5,height = 8,dpi=800)

#-----------------------------------------------------------------------------------------------------------------------

table(Physeq_rel_Phylum@sam_data$Age_Group)
Unique_Sam_Phy <- subset_samples(Physeq_rel_Phylum, Type == "Unique")

Age_Geoup_1_4_Phy <-subset_samples(Unique_Sam_Phy, Age_Group =="1-4 years")
#For 5 and above
topN = 10# all others will be grouped in "Others"

topPhylum_1_4 <- Age_Geoup_1_4_Phy %>%psmelt %>% group_by(Phylum) %>% summarise(Abundance=sum(Abundance))%>%
  arrange(desc(Abundance)) %>% mutate(aggPhylum=as.factor(case_when(
    row_number()<=topN~Phylum, row_number()>topN~'Others'))) %>% dplyr::select(-Abundance) %>%head(n=topN+1)

### CREATE an object that will be fed into ggplot
plotData_Phylum_1_4 <- Age_Geoup_1_4_Phy %>%
                       psmelt %>%inner_join(.,topPhylum_1_4, by="Phylum") %>%
                       aggregate(Abundance~TP+aggPhylum+Treatmentcode,data=., FUN=mean)%>%
                       mutate(Treatmentcode=factor(Treatmentcode,levels=c("Placebo","Azithromycin")))%>%
                       rename(Phylum=aggPhylum)

plotData_Phylum_1_4$Phylum <- factor(plotData_Phylum_1_4$Phylum,levels = plotData_Phylum_1_4 %>%group_by(Phylum) %>%summarise(total = sum(Abundance)) %>%arrange(desc(total)) %>%pull(Phylum))

Phylum_stacked_bar_1_4 <- ggplot(plotData_Phylum_1_4,aes(x = Treatmentcode, y = Abundance, fill = Phylum)) +
                          geom_bar(stat = "identity",position = "fill",width = 0.9,color = "black",size = 0.1) +
                          facet_grid(~TP, scales = "fixed", space = "fixed") +
                          scale_y_continuous(labels = scales::percent_format(accuracy = 1),expand = c(0, 0)) +
                          scale_x_discrete(expand = c(0, 0)) +
                          #scale_fill_brewer(palette = "Set3") +
                          scale_fill_manual(values = phylum_colors)+
                          labs(title = "Phylum-Level Microbial Composition (1-4 yrs)",
                          x = "",
                          y = "Relative Abundance (%)",
                          fill = "Phylum") +
                          theme_classic(base_size = 14) +
                          theme(panel.spacing.x = unit(0.4, "lines"),  # 🔥 controls gap between facets
                          axis.text.x = element_text(angle = 45, hjust = 1),
                          strip.background = element_rect(fill = "grey90", color = NA),
                          strip.text = element_text(face = "bold"),
                          plot.title = element_text(hjust = 0.5, face = "bold"),
                          legend.position = "right",
                          legend.title = element_text(face = "bold"))

Phylum_stacked_bar_1_4

#-------------------------------------------------------------------------------------
ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Phylum/1.Phylum_Analysis/Phylum_stacked_bar_1_4.png", plot = Phylum_stacked_bar_1_4,width = 8.5,height = 8,dpi=800)
#_------------------------------------------------------------------------#
Age_Geoup__5_Phy <-subset_samples(Unique_Sam_Phy, Age_Group ==">=5 years")

#For 5 and above

topN = 10# all others will be grouped in "Others"

topPhylum__5 <- Age_Geoup__5_Phy %>%psmelt %>% group_by(Phylum) %>% summarise(Abundance=sum(Abundance))%>%
  arrange(desc(Abundance)) %>% mutate(aggPhylum=as.factor(case_when(
    row_number()<=topN~Phylum, row_number()>topN~'Others'))) %>% dplyr::select(-Abundance) %>%head(n=topN+1)

### CREATE an object that will be fed into ggplot
plotData_Phylum__5 <- Age_Geoup__5_Phy %>%
                      psmelt %>%inner_join(.,topPhylum__5, by="Phylum") %>%
                      aggregate(Abundance~TP+aggPhylum+Treatmentcode,data=., FUN=mean)%>%
                      mutate(Treatmentcode=factor(Treatmentcode,levels=c("Placebo","Azithromycin")))%>%
                      rename(Phylum=aggPhylum)

plotData_Phylum__5$Phylum <- factor(plotData_Phylum__5$Phylum,levels = plotData_Phylum__5 %>%group_by(Phylum) %>%summarise(total = sum(Abundance)) %>%arrange(desc(total)) %>%pull(Phylum))

Phylum_stacked_bar__5 <- ggplot(plotData_Phylum__5,aes(x = Treatmentcode, y = Abundance, fill = Phylum)) +
                         geom_bar(stat = "identity",position = "fill",width = 0.9,color = "black",size = 0.1) +
                         facet_grid(~TP, scales = "fixed", space = "fixed") +
                         scale_y_continuous(labels = scales::percent_format(accuracy = 1),expand = c(0, 0)) +
                         scale_x_discrete(expand = c(0, 0)) +
                         #scale_fill_brewer(palette = "Set3") +
                         scale_fill_manual(values = phylum_colors)+
                         labs(title = "Phylum-Level Microbial Composition (>=5 yrs)",
                         x = "",
                         y = "Relative Abundance (%)",
                         fill = "Phylum") +
                         theme_classic(base_size = 14) +
                         theme(panel.spacing.x = unit(0.4, "lines"),  # 🔥 controls gap between facets
                         axis.text.x = element_text(angle = 45, hjust = 1),
                         strip.background = element_rect(fill = "grey90", color = NA),
                         strip.text = element_text(face = "bold"),
                         plot.title = element_text(hjust = 0.5, face = "bold"),
                         legend.position = "right",
                         legend.title = element_text(face = "bold"))

Phylum_stacked_bar__5
#-------------------------------------------------------------------------------------
ggsave("/Users/mdnaiemhossain/4.Caz-Micro-v4/Phylum/1.Phylum_Analysis/Phylum_stacked_bar__5.png", plot = Phylum_stacked_bar__5,width = 8.5,height = 8,dpi=800)
#-----------------------------------------------------------------------------------------------------------------------------------------
#-----------------------------------------------------------------------------------------------------------------------------------------
dev.off()
#-------------------------- Done ---------------------------------------------------------------------------------------------------------
