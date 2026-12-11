#------------------- Set Directory------------------------------------------------
setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4")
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

#old files 
Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv",check.names = F)


#-------------------==== Genus Analysis ====== ---------------------------

library(dplyr)

#Genus_Abun_MaT <- read.csv("/Users/mdnaiemhossain/2.Caz_Microbiome_02/1.Analysis_Output_Data_All/genus_filtered_matrix.csv",check.names = FALSE) %>% select(-taxonomy_id, -taxonomy_lvl) %>%select(-contains(".bracken_frac")) 

# ✅ Fix column names AFTER creation
#colnames(Genus_Abun_MaT) <- gsub("\\.filtered\\.bracken_num", "", colnames(Genus_Abun_MaT))

rm(list = ls());gc()

library(dplyr)

Genus_Abun_MaT <- read.csv(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/1.Analysis_Output_Data_All/genus_filtered_matrix.csv",
  check.names = FALSE) %>%
  select(-taxonomy_id, -taxonomy_lvl, -contains(".bracken_frac")) %>%
  rename_with(~ gsub("\\.filtered\\.bracken_num", "", .))%>%column_to_rownames("name") %>%   
  t() %>%                          # transpose
  as.data.frame() %>%              # matrix → data.frame
  rownames_to_column("SampleID") %>%
  mutate(SampleID = str_replace(SampleID,"(DS-)(\\d+)$",function(x) {
    prefix <- str_match(x, "(DS-)")[,2]
    num    <- str_match(x, "(\\d+)$")[,2]
    paste0(prefix, str_pad(num, width = 4, pad = "0"))}))


dim(Genus_Abun_MaT)

  Genus_Abun_MaT <- read.csv(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/1.Analysis_Output_Data_All/genus_filtered_matrix.csv",
  check.names = FALSE) %>%
  select(-taxonomy_id, -taxonomy_lvl, -contains(".bracken_frac")) %>%
  rename_with(~ gsub("\\.filtered\\.bracken_num", "", .))%>%column_to_rownames("name") %>%   
  t() %>%                          # transpose
  as.data.frame() %>%              # matrix → data.frame
  rownames_to_column("SampleID") %>%select(-matches("virus", ignore.case = TRUE))%>%
  mutate(SampleID = str_replace(SampleID,"(DS-)(\\d+)$",function(x) {
    prefix <- str_match(x, "(DS-)")[,2]
    num    <- str_match(x, "(\\d+)$")[,2]
    paste0(prefix, str_pad(num, width = 4, pad = "0"))}))
  
dim(Genus_Abun_MaT)
  


write.csv(Genus_Abun_MaT,"/Users/mdnaiemhossain/4.Caz-Micro-v4/2.Analysis/1.Overall/5.Genus_Analysis/genus_processed_matrix.csv",row.names = FALSE)


#------------------------------------------------------------

# ===============================
# STEP 2: LOAD METADATA
# ===============================
Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv",check.names = FALSE)

# ===============================
# STEP 3: MATCH SAMPLES (filter those sample that have metadata)
# ===============================
Genus_Abun_MaT <- Genus_Abun_MaT %>%filter(SampleID %in% Merged_Meta$SampleID)

# ===============================
# STEP 4: BUILD ABUNDANCE MATRIX
# ===============================
Abundence_Matrix_Genus <- Genus_Abun_MaT %>%column_to_rownames("SampleID") %>%data.matrix()

# ===============================
# STEP 5: PREPARE METADATA
# ===============================
Merged_Meta_req_Genus <- Merged_Meta %>%
  filter(SampleID %in% rownames(Abundence_Matrix_Genus)) %>%
  column_to_rownames("SampleID")

# ===============================
# STEP 6: MATCH ORDER (CRITICAL)
# ===============================
Abundence_Matrix_Genus <- Abundence_Matrix_Genus[
  rownames(Merged_Meta_req_Genus), , drop = FALSE]

# ===============================
# STEP 7: BUILD PHYLOSEQ OBJECT
# ===============================
OTU_Genus <- otu_table(Abundence_Matrix_Genus, taxa_are_rows = FALSE)
META_Genus <- sample_data(Merged_Meta_req_Genus)

tax_Genus <- data.frame(Genus = colnames(Abundence_Matrix_Genus))
rownames(tax_Genus) <- colnames(Abundence_Matrix_Genus)
tax_Genus <- tax_table(as.matrix(tax_Genus))

Physeq_Genus <- phyloseq(OTU_Genus, META_Genus, tax_Genus)

# ===============================
# STEP 8: CLEAN PHYLOSEQ
# ===============================
Physeq_Genus <- Physeq_Genus %>%prune_samples(sample_sums(.) > 0, .) %>%prune_taxa(taxa_sums(.) > 0, .)

# ===============================
# SAVE PHYLOSEQ
# ===============================
saveRDS(
  Physeq_Genus,
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/2.Analysis/1.Overall/5.Genus_Analysis/Physeq_Genus.rds")

# ===============================
# STEP 9: RELATIVE ABUNDANCE
# ===============================
Physeq_Genus_TC <- transform_sample_counts(Physeq_Genus,function(x) x / sum(x))

saveRDS(Physeq_Genus_TC,"/Users/mdnaiemhossain/4.Caz-Micro-v4/2.Analysis/1.Overall/5.Genus_Analysis/Physeq_Genus_TC.rds")

# ===============================
# STEP 10: LONG FORMAT (FOR PLOTS)
# ===============================
Physeq_Genus_LF <- psmelt(Physeq_Genus_TC)
saveRDS(Physeq_Genus_LF,"/Users/mdnaiemhossain/4.Caz-Micro-v4/2.Analysis/1.Overall/5.Genus_Analysis/Physeq_Genus_LF.rds")

# ===============================
# DONE ✅
# ===============================
