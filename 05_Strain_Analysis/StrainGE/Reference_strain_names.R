#title: NCBI names of the StrainGST reference genomes
#author:
#  name: Md Naiem Hossain
#  affiliation: Research Officer, icddr,b
#study: CAZ trial - E. coli strains in stool metagenomes (StrainGE / StrainGST)
#input:  straingst_master.csv in the StrainGE output folder
#output: Reference_strain_names.csv in this folder (one row per reference genome)
#run:    open in RStudio and click "Source". Needs an internet connection.
#
# straingst_master.csv only gives each reference genome as an NCBI accession
# (for example GCF_002854065.1). This script looks every accession up in the
# NCBI Datasets database and writes one CSV with the species, strain name and
# where each reference strain was isolated.
# NCBI documentation of the service: https://www.ncbi.nlm.nih.gov/datasets/docs/v2/api/
#
# Sections
#   1. Workspace & packages
#   2. Reference genomes found by StrainGST
#   3. NCBI lookup, 100 accessions per request
#   4. Final table & save


# ── Section 1 │ Workspace & packages ──────────────────────────────────────────

setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Strain_Analysis/1.StrainGE_output/2. Reference_strain_names")
getwd()

library(tidyverse);    library(jsonlite)   # data handling; reading the NCBI answer (JSON)

rm(list = ls()); gc()

base_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Strain_Analysis/1.StrainGE_output"   # the data folder


# ── Section 2 │ Reference genomes found by StrainGST ──────────────────────────

straingst <- read_csv(file.path(base_dir, "straingst_master.csv"), show_col_types = FALSE)

# One row per reference genome, with how often StrainGST called it
reference_list <- straingst %>%
  group_by(strain) %>%
  summarise(
    n_calls   = n(),                    # number of strain calls
    n_samples = n_distinct(sample_id)   # number of samples it was found in
  ) %>%
  arrange(desc(n_calls))

nrow(reference_list)   # number of different reference genomes
reference_list[1:5, ]


# ── Section 3 │ NCBI lookup, 100 accessions per request ───────────────────────

# The columns we keep from the NCBI answer, and the names they get in our table
ncbi_columns <- c(
  strain           = "accession",
  organism         = "organism.organism_name",
  strain_name      = "organism.infraspecific_names.strain",
  isolate_name     = "organism.infraspecific_names.isolate",
  assembly_name    = "assembly_info.assembly_name",
  assembly_level   = "assembly_info.assembly_level",
  isolation_source = "assembly_info.biosample.isolation_source",
  host             = "assembly_info.biosample.host",
  country          = "assembly_info.biosample.geo_loc_name",
  collection_date  = "assembly_info.biosample.collection_date",
  submitter        = "assembly_info.submitter"
)

# Accessions in groups of 100 (NCBI answers one request with up to 1000 genomes)
batches <- split(reference_list$strain, ceiling(seq_along(reference_list$strain) / 100))

ncbi_info <- tibble()

for (batch in batches) {
  url     <- paste0("https://api.ncbi.nlm.nih.gov/datasets/v2/genome/accession/",
                    paste(batch, collapse = ","), "/dataset_report?page_size=1000")
  reports <- fromJSON(url, flatten = TRUE)$reports %>% as_tibble()

  ncbi_info <- bind_rows(ncbi_info, reports %>% select(any_of(ncbi_columns)))   # any_of: a column NCBI leaves out becomes NA

  Sys.sleep(0.5)          # stay well below NCBI's limit of 5 requests per second
}

nrow(ncbi_info)           # should equal nrow(reference_list)
ncbi_info[1:5, ]


# ── Section 4 │ Final table & save ────────────────────────────────────────────

reference_names <- reference_list %>%
  left_join(ncbi_info, by = "strain") %>%
  mutate(
    # Some genomes are registered with an isolate name instead of a strain name
    strain_name = coalesce(strain_name, isolate_name),
    # Species only (NCBI sometimes adds a serotype or strain, e.g. "Escherichia coli O157:H7")
    species     = word(organism, 1, 2),
    # Full name, without writing the strain twice when NCBI already put it in the organism name
    full_name   = case_when(
      is.na(strain_name)                           ~ organism,
      str_detect(organism, fixed(strain_name))     ~ organism,
      TRUE                                         ~ paste(organism, strain_name)
    )
  ) %>%
  select(strain, species, organism, strain_name, full_name, n_calls, n_samples,
         assembly_name, assembly_level, isolation_source, host, country,
         collection_date, submitter)

# Checks: accessions NCBI did not return, species found, genomes without a strain name
stopifnot("Some accessions were not returned by NCBI!" = all(!is.na(reference_names$organism)))
print(count(reference_names, species, sort = TRUE))
print(reference_names %>% filter(is.na(strain_name)) %>% select(strain, organism))

reference_names[1:5, ]

write_csv(reference_names, "Reference_strain_names.csv")
