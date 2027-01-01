# ── CAZ metadata processing ───────────────────────────────────────────────────

# Joins the treatment codes, household size and sample metadata into
# Merged_CAZ_Meta.csv, the metadata table used by every downstream script.

# ── Working directory ─────────────────────────────────────────────────────────

setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data")
getwd()

# ── Libraries ─────────────────────────────────────────────────────────────────

library(dplyr)
library(ggplot2)
library(scales)
library(grid)
library(stringr)
library(tibble)
library(tidyr)
library(phyloseq)
list.files()
rm(list = ls());gc()

# ── Treatment codes and household information ─────────────────────────────────

Treatment_Data_A <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Treatmentcode_A.csv", check.names = F)
Treatment_Data_B <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Treatmentcode_B.csv", check.names = F)
Treatment_Data_C <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/CAZ_Data_Unblinded -IndexCase.csv",
                             check.names = FALSE) %>% select(IndexID, TotMem) %>% rename(CAZ_HH = IndexID) %>% filter(CAZ_HH != "")

Treatment_Data <- Treatment_Data_A %>% inner_join(Treatment_Data_B, by = 'PID')

# Type: Unique = one PID per TreatID, Multiple = more than one
Treatment_Data_P <- Treatment_Data %>%
  group_by(TreatID) %>%
  mutate(HH_Count = n(), Type = ifelse(n() == 1, "Unique", "Multiple")) %>% ungroup() %>%
  distinct(TreatID, .keep_all = TRUE) %>%
  mutate(CAZ_HH = sub("^(CAZ-[^-]+)-.*$", "\\1", PID)) %>% inner_join(Treatment_Data_C, by = "CAZ_HH") %>%
  mutate(Total_Family_Mem = case_when(
    TotMem == 1  ~ "One",
    TotMem == 2  ~ "Two",
    TotMem == 3  ~ "Three",
    TotMem == 4  ~ "Four",
    TotMem == 5  ~ "Five",
    TotMem == 6  ~ "Six",
    TotMem == 7  ~ "Seven",
    TotMem == 8  ~ "Eight",
    TotMem == 9  ~ "Nine",
    TotMem == 10 ~ "Ten",
    TotMem == 11 ~ "Eleven",
    TotMem == 12 ~ "Twelve",
    TotMem == 13 ~ "Thirteen",
    TotMem == 14 ~ "Fourteen",
    TotMem == 15 ~ "Fifteen",
    TRUE ~ as.character(TotMem)))

write.csv(Treatment_Data_P, "/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Treatment_Data_P.csv", row.names = F)

# ── Merge with the sample metadata ────────────────────────────────────────────

# 12204-DS-0009 is excluded because of a sequencing-run error
Caz_Meta_Data <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/CAZ-metadata-simple.csv", check.names = F) %>% filter(!TP %in% c("NC", "EC"), SampleID != "12204-DS-0009")
dim(Caz_Meta_Data)

Merged_Meta <-  Caz_Meta_Data %>% inner_join(Treatment_Data_P, by = "CAZ_HH") %>% mutate(Gender = ifelse(Sex == 1, "Male", "Female")) %>%
  mutate(Age_Group = case_when(
    AgeYr  <= 4 ~ "1-4 years",
    AgeYr  > 4 ~ ">=5 years",
    TRUE ~ "Other/Unknown"))

# Age-specific analyses must be restricted to the Unique samples, because only
# these carry the participant's true age
write.csv(Merged_Meta, "/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv", row.names = F)
Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv", check.names = F)
dim(Merged_Meta)
