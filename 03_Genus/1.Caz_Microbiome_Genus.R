# ── Genus-level phyloseq object ───────────────────────────────────────────────

# Builds and saves the raw, relative-abundance and long-format genus data.

# ── Working directory ─────────────────────────────────────────────────────────

setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4")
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

# Metadata
Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv", check.names = F)

# ── Genus abundance matrix ────────────────────────────────────────────────────

library(dplyr)

rm(list = ls());gc()

library(dplyr)

Genus_Abun_MaT <- read.csv(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/1.Analysis_Output_Data_All/genus_filtered_matrix.csv",
  check.names = FALSE) %>%
  select(-taxonomy_id, -taxonomy_lvl, -contains(".bracken_frac")) %>%
  rename_with(~ gsub("\\.filtered\\.bracken_num", "", .)) %>% column_to_rownames("name") %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column("SampleID") %>%
  mutate(SampleID = str_replace(SampleID, "(DS-)(\\d+)$", function(x) {
    prefix <- str_match(x, "(DS-)")[, 2]
    num    <- str_match(x, "(\\d+)$")[, 2]
    paste0(prefix, str_pad(num, width = 4, pad = "0"))}))

dim(Genus_Abun_MaT)

# Same import, with viral genera excluded
Genus_Abun_MaT <- read.csv(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/1.Analysis_Output_Data_All/genus_filtered_matrix.csv",
  check.names = FALSE) %>%
  select(-taxonomy_id, -taxonomy_lvl, -contains(".bracken_frac")) %>%
  rename_with(~ gsub("\\.filtered\\.bracken_num", "", .)) %>% column_to_rownames("name") %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column("SampleID") %>% select(-matches("virus", ignore.case = TRUE)) %>%
  mutate(SampleID = str_replace(SampleID, "(DS-)(\\d+)$", function(x) {
    prefix <- str_match(x, "(DS-)")[, 2]
    num    <- str_match(x, "(\\d+)$")[, 2]
    paste0(prefix, str_pad(num, width = 4, pad = "0"))}))

dim(Genus_Abun_MaT)

write.csv(Genus_Abun_MaT, "/Users/mdnaiemhossain/4.Caz-Micro-v4/2.Analysis/1.Overall/5.Genus_Analysis/genus_processed_matrix.csv", row.names = FALSE)

# Load the metadata
Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv", check.names = FALSE)

# Keep only samples that have metadata
Genus_Abun_MaT <- Genus_Abun_MaT %>% filter(SampleID %in% Merged_Meta$SampleID)

# Abundance matrix (samples x genera)
Abundence_Matrix_Genus <- Genus_Abun_MaT %>% column_to_rownames("SampleID") %>% data.matrix()

# Metadata for the matched samples
Merged_Meta_req_Genus <- Merged_Meta %>%
  filter(SampleID %in% rownames(Abundence_Matrix_Genus)) %>%
  column_to_rownames("SampleID")

# Match the sample order of the two tables before building the object
Abundence_Matrix_Genus <- Abundence_Matrix_Genus[
  rownames(Merged_Meta_req_Genus), , drop = FALSE]

# ── Build the phyloseq object ─────────────────────────────────────────────────

OTU_Genus <- otu_table(Abundence_Matrix_Genus, taxa_are_rows = FALSE)
META_Genus <- sample_data(Merged_Meta_req_Genus)

tax_Genus <- data.frame(Genus = colnames(Abundence_Matrix_Genus))
rownames(tax_Genus) <- colnames(Abundence_Matrix_Genus)
tax_Genus <- tax_table(as.matrix(tax_Genus))

Physeq_Genus <- phyloseq(OTU_Genus, META_Genus, tax_Genus)

# Drop empty samples and taxa
Physeq_Genus <- Physeq_Genus %>% prune_samples(sample_sums(.) > 0, .) %>% prune_taxa(taxa_sums(.) > 0, .)

saveRDS(
  Physeq_Genus,
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/2.Analysis/1.Overall/5.Genus_Analysis/Physeq_Genus.rds")

# Relative abundance
Physeq_Genus_TC <- transform_sample_counts(Physeq_Genus, function(x) x / sum(x))

saveRDS(Physeq_Genus_TC, "/Users/mdnaiemhossain/4.Caz-Micro-v4/2.Analysis/1.Overall/5.Genus_Analysis/Physeq_Genus_TC.rds")

# Long format for plots
Physeq_Genus_LF <- psmelt(Physeq_Genus_TC)
saveRDS(Physeq_Genus_LF, "/Users/mdnaiemhossain/4.Caz-Micro-v4/2.Analysis/1.Overall/5.Genus_Analysis/Physeq_Genus_LF.rds")
