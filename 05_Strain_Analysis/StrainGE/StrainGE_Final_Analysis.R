
# ── Section 1 │ Workspace & packages ──────────────────────────────────────────

setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Strain_Analysis/1.StrainGE_output")
getwd()

library(tidyverse)   # data handling and plots
library(patchwork)   # several plots in one figure
library(rstatix)     # wilcox_test(), adjust_pvalue(), add_significance(), add_xy_position()
library(ggpubr)      # stat_pvalue_manual(): test brackets on a plot

rm(list = ls()); gc()

set.seed(123)        # so the jittered points of Fig 1c look the same on every run

dir.create("Final_Analysis", showWarnings = FALSE)       # the results of this script go here
dir.create("Final_Analysis/PDF", showWarnings = FALSE)   # PDF copies of the figures


# ── Section 2 │ Data loading ──────────────────────────────────────────────────

# StrainGST strain calls: one row per strain found in a sample
#   i      = order in which the strain was found (0 = first)
#   strain = closest reference genome in the database (GCF accession)
#   rapct  = relative abundance of the strain (% of the whole sample)
straingst <- read_csv("straingst_master.csv", show_col_types = FALSE)

# Score = covt*acct*(even)^{2}
#-----------------------------------------------------------------------------
# ── Section 5 │ StrainGST round (i column) ─────────────────────────────────────

straingst <- read_csv("straingst_master.csv", show_col_types = FALSE)

# i = 0 is the first strain found in a sample, i = 1 the second, and so on
round_table <- straingst %>%
  mutate(round = factor(i + 1)) %>%                 # round 1, 2, 3 ... instead of 0, 1, 2 ...
  count(round, name = "n_calls") %>%
  mutate(
    pct   = 100 * n_calls / sum(n_calls),
    label = paste0(round(pct, 1), "%\n(n = ", n_calls, ")"))
print(round_table)

# One colour per round (same palette as the number-of-strains plot)
round_colours <- c("1" = "#E69F00", "2" = "#56B4E9", "3" = "#009E73", "4" = "#0072B2", "5" = "#D55E00")

plot_round <- ggplot(round_table, aes(x = round, y = pct, fill = round)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.5, alpha = 0.85) +
  geom_text(aes(label = label), vjust = -0.3, size = 4.5, lineheight = 0.9) +
  scale_fill_manual(values = round_colours, guide = "none") +
  scale_y_continuous(limits = c(0, 70), breaks = seq(0, 70, 10), expand = expansion(mult = c(0, 0.02))) +
  labs(title = paste0("StrainGST strain calls by round (n = ", nrow(straingst), ")"),
       x = "StrainGST round (i + 1)",
       y = "Strain calls (%)") +
  theme_bw(base_size = 16) +
  theme(
    axis.text        = element_text(size = 13, color = "black"),
    axis.title       = element_text(size = 18),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 16),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor = element_line(color = "grey92", linewidth = 0.2))
plot_round

# Save (PNG 800 dpi + PDF) and the table
ggsave("Final_Analysis/Step3_strainGST_round.png",     plot_round, width = 7, height = 7, units = "in", dpi = 800)
ggsave("Final_Analysis/PDF/Step3_strainGST_round.pdf", plot_round, width = 7, height = 7, units = "in", device = cairo_pdf)
write_csv(round_table %>% select(round, n_calls, pct), "Final_Analysis/Step3_strainGST_round.csv")





#-----------------------------------------------------------------------------

# One row per sample that was run through StrainGST (also samples with no strain)
detection <- read_csv("sample_detection_summary.csv", show_col_types = FALSE)


#--------------------------------------------------------------------

dim(detection)
head(detection)
table(detection$n_strain_predictions)


# ── Section 3 │ Number of strains per sample (bar plot) ───────────────────────
detection <- read_csv("sample_detection_summary.csv", show_col_types = FALSE)

dim(detection)
head(detection)
table(detection$n_strain_predictions)


# ── Section 3 │ Number of strains per sample (bar plot) ───────────────────────

# For each number of strains (0 to 5): number of samples and % of all samples
strain_count_table <- detection %>%
  count(n_strain_predictions, name = "n_samples") %>%
  mutate(
    pct   = 100 * n_samples / sum(n_samples),
    label = paste0(round(pct, 1), "%\n(n = ", n_samples, ")"))   # label above each bar
print(strain_count_table)

# One colour per number of strains (Okabe-Ito colours, readable for colour-blind people)
strain_count_colours <- c("0" = "#999999", "1" = "#E69F00", "2" = "#56B4E9",
                          "3" = "#009E73", "4" = "#0072B2", "5" = "#D55E00")

plot_strain_count <- ggplot(strain_count_table, aes(x = factor(n_strain_predictions), y = pct,
                                                    fill = factor(n_strain_predictions))) +
  geom_col(width = 0.65, color = "black", linewidth = 0.5, alpha = 0.85) +
  scale_fill_manual(values = strain_count_colours, guide = "none") +   # no legend: the x axis already names the bars
  geom_text(aes(label = label), vjust = -0.3, size = 4.5, lineheight = 0.9) +
  scale_y_continuous(limits = c(0, 40), breaks = seq(0, 40, 10), expand = expansion(mult = c(0, 0.02))) +
  #labs(title = expression(bold(paste("Number of ", bolditalic("E. coli"), " strains per sample"))),subtitle = paste0("All samples run through StrainGST (n = ", nrow(detection), ")"),x = expression(paste("Number of ", italic("E. coli"), " strains")),y = "Samples (%)") +
  labs(title = paste0("StrainGST summary (n = ", nrow(detection), ")"),
       x = expression(paste("Number of ", italic("E. coli"), " strains")),
       y = "Samples (%)") +
  theme_bw(base_size = 16) +
  theme(
    axis.text          = element_text(size = 13, color = "black"),
    axis.title         = element_text(size = 18),
    plot.title         = element_text(hjust = 0.5, face = "bold", size = 16),
    plot.subtitle      = element_text(hjust = 0.5, size = 13, color = "grey30"),
    panel.grid.major   = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor   = element_line(color = "grey92", linewidth = 0.2))
plot_strain_count

# Save the figure (PNG 800 dpi + PDF) and the table
ggsave("Final_Analysis/Step1_number_of_strains_all_samples.png",     plot_strain_count, width = 8, height = 7, units = "in", dpi = 800)
ggsave("Final_Analysis/PDF/Step1_number_of_strains_all_samples.pdf", plot_strain_count, width = 8, height = 7, units = "in", device = cairo_pdf)
write_csv(strain_count_table %>% select(n_strain_predictions, n_samples, pct),
          "Final_Analysis/Step1_number_of_strains_all_samples.csv")


# ── Section 4 │ Samples with and without a strain (bar plot) ─────────────────

# Two groups: no strain (strain_detected = 0) and strain detected (strain_detected = 1)
detected_table <- detection %>%
  mutate(strain_group = factor(ifelse(strain_detected == 1, "Strain detected", "No strain"),
                               levels = c("No strain", "Strain detected"))) %>%
  count(strain_group, name = "n_samples") %>%
  mutate(
    pct   = 100 * n_samples / sum(n_samples),
    label = paste0(round(pct, 1), "%\n(n = ", n_samples, ")"))   # label above each bar
print(detected_table)

# Grey = no strain, green = strain detected
detected_colours <- c("No strain" = "#999999", "Strain detected" = "#009E73")

plot_detected <- ggplot(detected_table, aes(x = strain_group, y = pct, fill = strain_group)) +
  geom_col(width = 0.55, color = "black", linewidth = 0.5, alpha = 0.85) +
  geom_text(aes(label = label), vjust = -0.3, size = 4.5, lineheight = 0.9) +
  scale_fill_manual(values = detected_colours, guide = "none") +
  scale_y_continuous(limits = c(0, 105), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0.02))) +
  labs(title = paste0("StrainGST summary (n = ", nrow(detection), ")"),
       x = NULL,
       y = "Samples (%)") +
  theme_bw(base_size = 16) +
  theme(
    axis.text          = element_text(size = 13, color = "black"),
    axis.title         = element_text(size = 18),
    plot.title         = element_text(hjust = 0.5, face = "bold", size = 16),
    panel.grid.major   = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor   = element_line(color = "grey92", linewidth = 0.2))
plot_detected

# Save the figure (PNG 800 dpi + PDF) and the table
ggsave("Final_Analysis/Step2_strain_detected_all_samples.png",     plot_detected, width = 6, height = 7, units = "in", dpi = 800)
ggsave("Final_Analysis/PDF/Step2_strain_detected_all_samples.pdf", plot_detected, width = 6, height = 7, units = "in", device = cairo_pdf)
write_csv(detected_table %>% select(strain_group, n_samples, pct),"Final_Analysis/Step2_strain_detected_all_samples.csv")

#-----------------------------------------------------------------------------------------------------------------------------------------
# Study metadata: one row per sample
metadata_raw <- read_csv("Alpha_merged_Meta_estimate_richness.csv", show_col_types = FALSE)

# Species read counts (large file: 781 samples x 12,482 species).
# Everything is read as text first, because one cell holds a letter.
species_raw <- read_csv("Caz_Species_merged.csv", col_types = cols(.default = col_character()))

# NCBI names of the reference genomes (made by 2. Reference_strain_names)
reference_names <- read_csv("2. Reference_strain_names/Reference_strain_names.csv", show_col_types = FALSE)

dim(straingst)
dim(detection)
dim(metadata_raw)
dim(species_raw)
dim(reference_names)

# ── Section 3 │ Merging the files ─────────────────────────────────────────────

# ── Sample IDs ────────────────────────────────────────────────────────────────
# Problem: StrainGST wrote run 13708 as "13708-DS-01", the metadata as "13708-DS-0001".
# Fix: "-DS-" followed by two digits becomes "-DS-00" + the two digits.
straingst <- straingst %>% mutate(sample_id = str_replace(sample_id, "-DS-(\\d\\d)$", "-DS-00\\1"))
detection <- detection %>% mutate(sample_id = str_replace(sample_id, "-DS-(\\d\\d)$", "-DS-00\\1"))

#--------------------------------------------------------------------------------
dim(straingst)
dim(detection)
dim(metadata_raw)
dim(species_raw)
dim(reference_names)
# ── Metadata ──────────────────────────────────────────────────────────────────
# All metadata columns are kept. The nine diversity columns are left out (see the
# notes at the top of the script).
metadata <- metadata_raw %>%
  select(-c(Observed, Chao1, se.chao1, ACE, se.ACE, Shannon, Simpson, InvSimpson, Fisher))

# ── Species table │ sequencing depth, E. coli and Shannon ─────────────────────
# Species counts as a number matrix (rows = samples, columns = species)
first_species_col <- which(names(species_raw) == "Age_Group") + 1   # species start after the metadata
counts <- as.matrix(species_raw[, first_species_col:ncol(species_raw)])
suppressWarnings(mode(counts) <- "numeric")    # text -> numbers (the one letter cell becomes NA)
counts[is.na(counts)] <- 0

classified_reads <- rowSums(counts)             # sequencing depth: reads assigned to a species
proportions      <- counts / classified_reads

# Four numbers per sample
species_numbers <- tibble(
  SampleID          = species_raw$SampleID,
  classified_reads  = classified_reads,
  ecoli_reads       = counts[, "Escherichia coli"],                            # reads assigned to E. coli
  ecoli_species_pct = 100 * ecoli_reads / classified_reads,                    # the same as % of the classified reads
  shannon           = -rowSums(proportions * log(proportions), na.rm = TRUE)   # na.rm drops the species with 0 reads
)

# ── Checks before merging ─────────────────────────────────────────────────────
# Every study sample has a StrainGST result and a row in the species table
stopifnot("Metadata samples without a StrainGST result!" = all(metadata$SampleID %in% detection$sample_id))
stopifnot("Metadata samples without species counts!"     = all(metadata$SampleID %in% species_numbers$SampleID))

# Every reference genome has a name
stopifnot("Reference genomes without a name!" = all(straingst$strain %in% reference_names$strain))

# Samples that were run through StrainGST but are not in the metadata.
# They belong to no participant, so they are not merged.
not_in_metadata <- detection %>% filter(!sample_id %in% metadata$SampleID)
print(not_in_metadata)

# ── Merge ─────────────────────────────────────────────────────────────────────
# Sample level (one row per sample): metadata + species table numbers + detection summary
dim(metadata)
dim(species_numbers)
dim(detection)


merged_samples <- metadata %>%
  left_join(species_numbers, by = "SampleID") %>%
  left_join(detection,       by = c("SampleID" = "sample_id"))

dim(merged_samples)

# Strain level (one row per strain call): add the strain calls and the strain names.
# A sample with no strain keeps one row; its strain columns stay empty (NA).
dim(straingst)
dim(reference_names)

dim(merged_samples)

merged <- merged_samples %>%
  left_join(straingst, by = c("SampleID" = "sample_id")) %>%
  left_join(reference_names %>% select(strain, strain_name), by = "strain") %>%
  relocate(strain_name, .after = strain)


dim(merged)
merged %>% distinct(SampleID) %>% nrow()   # 781 samples
sum(is.na(merged$strain))                  # 117 samples with no strain


# Check: rows = strain calls of the study samples + study samples with no strain
stopifnot("The merged table has an unexpected number of rows!" =
            nrow(merged) == sum(straingst$sample_id %in% metadata$SampleID) + sum(merged_samples$strain_detected == 0))

dim(merged)
print(n_distinct(merged$SampleID))    # study samples
print(n_distinct(merged$PID))         # participants
print(sum(!is.na(merged$strain)))     # strain calls
print(sum(is.na(merged$strain)))      # samples with no strain

merged[1:5, c("SampleID", "PID", "TP", "Treatmentcode", "n_strain_predictions", "i", "strain", "strain_name", "rapct")]

# ── Section 4 │ Saving the merged file ────────────────────────────────────────

write_csv(merged, "Final_Analysis/StrainGE_merged.csv")

list.files("Final_Analysis")

#-----------------Trail-02----------------------------------------------
# ── Section 1 │ Workspace & packages ──────────────────────────────────────────

setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/1.Strain_Analysis/1.StrainGE_output")

library(tidyverse)

dir.create("Final_Analysis/PDF", showWarnings = FALSE)


# ── Section 2 │ Data loading ──────────────────────────────────────────────────

merged <- read_csv("Final_Analysis/StrainGE_merged.csv", show_col_types = FALSE)

dim(merged)                          # 1488 rows: strain calls + samples with no strain
table(merged$i, useNA = "always")    # 0 to 4 = strain call order; NA = no strain


# ── Section 3 │ Subsets: one row per sample ──────────────────────────────────

# All study samples (781): first strain (i = 0) + the empty row of samples with no strain (i = NA)
all_samples <- merged %>%
  filter(i == 0 | is.na(i)) %>%
  mutate(
    TP            = factor(TP, levels = c("D-01", "D-04", "D-180")),
    Treatmentcode = factor(Treatmentcode, levels = c("Placebo", "Azithromycin")))

# Samples with a strain (664): first strain only (i = 0)
first_strain <- all_samples %>%
  filter(i == 0) %>%
  mutate(strain_count = factor(n_strain_predictions, levels = 1:5))

# Checks: one row per sample
stopifnot("A sample has more than one row!" = n_distinct(all_samples$SampleID)  == nrow(all_samples))
stopifnot("A sample has more than one row!" = n_distinct(first_strain$SampleID) == nrow(first_strain))

nrow(all_samples)                                    # 781 study samples
nrow(first_strain)                                   # 664 samples with a strain
table(all_samples$TP, all_samples$Treatmentcode)     # all samples per time point and arm
table(first_strain$TP, first_strain$Treatmentcode)   # samples with a strain per time point and arm


# ── Section 4 │ Percentages ───────────────────────────────────────────────────

# 0 strains (no strain): % of all samples of that arm and time point
no_strain_bars <- all_samples %>%
  group_by(TP, Treatmentcode) %>%
  summarise(
    n_samples = sum(is.na(i)),
    n_group   = n(),
    .groups   = "drop") %>%
  mutate(
    strain_count = "0",
    pct          = 100 * n_samples / n_group)

# 1 to 5 strains: % of the samples with a strain of that arm and time point
strain_count_bars <- first_strain %>%
  count(TP, Treatmentcode, strain_count, name = "n_samples", .drop = FALSE) %>%   # .drop = FALSE keeps counts of 0
  group_by(TP, Treatmentcode) %>%
  mutate(
    n_group = sum(n_samples),
    pct     = 100 * n_samples / n_group) %>%
  ungroup() %>%
  mutate(strain_count = as.character(strain_count))

# Both together; 0 (no strain) is the first bar pair of each panel
plot_bars <- bind_rows(no_strain_bars, strain_count_bars) %>%
  mutate(strain_count = factor(strain_count, levels = as.character(0:5)))
print(plot_bars, n = Inf)


# ── Section 5 │ Plot ──────────────────────────────────────────────────────────

treatment_colours <- c("Placebo" = "#648FFF", "Azithromycin" = "#EE6AA7")

plot_strains <- ggplot(plot_bars, aes(x = strain_count, y = pct, fill = Treatmentcode)) +
  geom_col(position = position_dodge(width = 0.8), width = 0.75, color = "black", linewidth = 0.4, alpha = 0.6) +
  geom_text(aes(label = round(pct)), position = position_dodge(width = 0.8), vjust = -0.5, size = 3.8) +
  facet_wrap(~TP, nrow = 1) +
  scale_fill_manual(values = treatment_colours) +
  scale_y_continuous(limits = c(0, 60), breaks = seq(0, 60, 10), expand = expansion(mult = c(0, 0.03))) +
  labs(title = expression(bold(paste("Distribution of ", bolditalic("E. coli"), " strains per sample"))),
       x     = expression(paste("Number of ", italic("E. coli"), " strains")),
       y     = "Samples (%)",
       fill  = NULL) +
  theme_bw(base_size = 16) +
  theme(
    plot.title       = element_text(hjust = 0.5, size = 17),
    axis.text        = element_text(size = 13, color = "black"),
    axis.title       = element_text(size = 18),
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text       = element_text(face = "bold", size = 15),
    panel.spacing    = unit(0.8, "lines"),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor = element_line(color = "grey92", linewidth = 0.2),
    legend.position  = "top",
    legend.text      = element_text(size = 14),
    legend.key.size  = unit(0.6, "cm"))
plot_strains


# ── Section 6 │ Saving ────────────────────────────────────────────────────────

ggsave("Final_Analysis/Fig1b_strains_per_sample_no_strain.png",     plot_strains, width = 14, height = 7, units = "in", dpi = 800)
ggsave("Final_Analysis/PDF/Fig1b_strains_per_sample_no_strain.pdf", plot_strains, width = 14, height = 7, units = "in", device = cairo_pdf)
write_csv(plot_bars %>% select(TP, Treatmentcode, strain_count, n_samples, n_group, pct),
          "Final_Analysis/Fig1b_strains_per_sample_no_strain.csv")
#-------------------------------------------------------------------------------------
# ── Section 7 │ Sample table and house style (needed by Fig 1c and Fig 2) ──────

library(rstatix)   # wilcox_test(), adjust_pvalue(), add_significance(), add_xy_position()
library(ggpubr)    # stat_pvalue_manual()
set.seed(123)      # same jitter on every run

# One row per sample (781). strain_abundance = sum of rapct over the strains of the
# sample; na.rm = TRUE gives 0 for samples with no strain (rapct is NA there).
samples <- merged %>%
  group_by(SampleID, PID, TP, Treatmentcode) %>%
  summarise(
    strain_abundance = sum(rapct, na.rm = TRUE),
    .groups = "drop") %>%
  mutate(
    TP            = factor(TP, levels = c("D-01", "D-04", "D-180")),
    Treatmentcode = factor(Treatmentcode, levels = c("Placebo", "Azithromycin")))

nrow(samples)                        # 781
sum(samples$strain_abundance == 0)   # 117 samples with no strain

# House style
treatment_colours <- c("Placebo" = "#648FFF", "Azithromycin" = "#EE6AA7")

theme_caz <- theme_bw(base_size = 16) +
  theme(
    panel.spacing    = unit(0.6, "lines"),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 13, color = "black"),
    axis.text.y      = element_text(size = 13, color = "black"),
    axis.title       = element_text(size = 18),
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text       = element_text(face = "bold", size = 14),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 16),
    legend.position  = "none",
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor = element_line(color = "grey92", linewidth = 0.2))

straight_x_labels <- theme(axis.text.x = element_text(angle = 0, hjust = 0.5, size = 13, color = "black"))

abundance_label <- expression(paste(italic("E. coli"), " strain abundance(%)"))
# ── Figure 1c (all samples) │ Strain abundance, samples with no strain = 0 ──────
# All 781 samples. A sample with no strain has abundance 0 (NA -> 0).
# log10(0) does not exist, so 0.01 is added before the log; the lowest real
# abundance is 0.035%, so the zeros sit clearly below all detected samples.
all_abundance <- samples %>%
  mutate(
    strain_abundance = replace_na(strain_abundance, 0),
    log_abundance    = log10(strain_abundance + 0.01))

# Wilcoxon test (Placebo vs Azithromycin) at each time point, BH adjusted
stat.test_abundance_all <- all_abundance %>%
  group_by(TP) %>%
  wilcox_test(strain_abundance ~ Treatmentcode) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance() %>%
  add_xy_position(x = "Treatmentcode")
stat.test_abundance_all$y.position <- max(all_abundance$log_abundance) + 0.25   # bracket above the highest point (log scale)
print(stat.test_abundance_all)

plot_abundance_all <- ggplot(all_abundance, aes(x = Treatmentcode, y = log_abundance, fill = Treatmentcode)) +
  geom_jitter(color = "black", width = 0.15, height = 0, size = 1.8, alpha = 0.85, shape = 21, stroke = 0.4) +
  geom_boxplot(width = 0.55, outlier.shape = NA, color = "black", alpha = 0.5) +
  facet_wrap(~TP, nrow = 1) +
  scale_fill_manual(values = treatment_colours) +
  scale_y_continuous(breaks = log10(c(0, 0.1, 1, 10, 100) + 0.01), labels = c("0", "0.1", "1", "10", "100"),
                     expand = expansion(mult = c(0.05, 0.15))) +
  stat_pvalue_manual(stat.test_abundance_all, label = "p.adj.signif", tip.length = 0.01, hide.ns = FALSE, size = 6) +
  labs(title = "", x = NULL, y = abundance_label) +
  theme_caz
plot_abundance_all

ggsave("Final_Analysis/Fig1c_strain_abundance_all_samples.png",     plot_abundance_all, width = 7.8, height = 7.8, units = "in", dpi = 800)
ggsave("Final_Analysis/PDF/Fig1c_strain_abundance_all_samples.pdf", plot_abundance_all, width = 7.8, height = 7.8, units = "in", device = cairo_pdf)
write_csv(as_tibble(stat.test_abundance_all) %>% select(TP, group1, group2, n1, n2, p, p.adj, p.adj.signif),
          "Final_Analysis/Fig1c_strain_abundance_all_samples_test.csv")



#----------------------------------------------------------------
# ── Figure 2 (all samples) │ Strain abundance over time, no strain = 0 ────────
# All 781 samples. A sample with no strain has abundance 0 (NA -> 0).
# log10(0) does not exist, so 0.01 is added before the log (lowest real abundance is 0.035%).
all_abundance <- samples %>%
  mutate(
    strain_abundance = replace_na(strain_abundance, 0),
    log_abundance    = log10(strain_abundance + 0.01))

# Check: one sample per participant and time point
stopifnot("A participant has two samples at one time point!" =
            nrow(distinct(all_abundance, PID, TP)) == nrow(all_abundance))

# One row per participant, one column per time point
abundance_wide_all <- all_abundance %>%
  select(PID, Treatmentcode, TP, log_abundance) %>%
  pivot_wider(names_from = TP, values_from = log_abundance)

# The three comparisons: participants with a sample at both time points (0 counts as a value)
time_pairs_all <- bind_rows(
  abundance_wide_all %>% transmute(PID, Treatmentcode, group1 = "D-01", group2 = "D-04",  before = `D-01`, after = `D-04`),
  abundance_wide_all %>% transmute(PID, Treatmentcode, group1 = "D-01", group2 = "D-180", before = `D-01`, after = `D-180`),
  abundance_wide_all %>% transmute(PID, Treatmentcode, group1 = "D-04", group2 = "D-180", before = `D-04`, after = `D-180`)
) %>%
  filter(!is.na(before), !is.na(after))   # removes only participants with a missing sample

# Paired Wilcoxon test per arm and comparison; BH over the six tests
stat.test_time_all <- time_pairs_all %>%
  group_by(Treatmentcode, group1, group2) %>%
  summarise(
    n_pairs       = n(),
    median_change = median(after - before),                                   # log10 scale
    p             = wilcox.test(after, before, paired = TRUE, exact = FALSE)$p.value,   # exact = FALSE: many ties at 0
    .groups = "drop") %>%
  adjust_pvalue(method = "BH") %>%
  add_significance() %>%
  mutate(y.position = case_when(                       # height of the bracket (log10 scale)
    group1 == "D-01" & group2 == "D-04"  ~ 1.90,
    group1 == "D-04" & group2 == "D-180" ~ 2.15,
    group1 == "D-01" & group2 == "D-180" ~ 2.40))
print(stat.test_time_all)

plot_abundance_time_all <- ggplot(all_abundance, aes(x = TP, y = log_abundance, fill = Treatmentcode)) +
  geom_jitter(color = "black", width = 0.15, height = 0, size = 1.8, alpha = 0.85, shape = 21, stroke = 0.4) +
  geom_boxplot(width = 0.55, outlier.shape = NA, color = "black", alpha = 0.5) +
  facet_wrap(~Treatmentcode, nrow = 1) +
  scale_fill_manual(values = treatment_colours) +
  scale_y_continuous(breaks = log10(c(0, 0.1, 1, 10, 100) + 0.01), labels = c("0", "0.1", "1", "10", "100"),
                     expand = expansion(mult = c(0.05, 0.05))) +
  stat_pvalue_manual(stat.test_time_all, label = "p.adj.signif", tip.length = 0.01, hide.ns = FALSE, size = 6) +
  labs(title = expression(bold(paste(bolditalic("E. coli"), " strain abundance over time"))),
       x = NULL, y = abundance_label) +
  theme_caz + straight_x_labels
plot_abundance_time_all

ggsave("Final_Analysis/Fig2_strain_abundance_over_time_all_samples.png",     plot_abundance_time_all, width = 9, height = 7.8, units = "in", dpi = 800)
ggsave("Final_Analysis/PDF/Fig2_strain_abundance_over_time_all_samples.pdf", plot_abundance_time_all, width = 9, height = 7.8, units = "in", device = cairo_pdf)
write_csv(stat.test_time_all %>% select(Treatmentcode, group1, group2, n_pairs, median_change, p, p.adj, p.adj.signif),
          "Final_Analysis/Table2_abundance_over_time_tests_all_samples.csv")

#-------------------------------------------------------------------------------------------------------------------


# ── Plot │ E. coli strain positive / negative per arm and time point ──────────

# Counts and % per arm, time point and status; label = "n (%)" inside each bar part
status_long <- strain_status %>%
  count(Treatmentcode, TP, ecoli_status, name = "n_samples") %>%
  group_by(Treatmentcode, TP) %>%
  mutate(
    n_total = sum(n_samples),
    pct     = 100 * n_samples / n_total,
    label   = paste0(n_samples, "\n(", round(pct), "%)")) %>%
  ungroup() %>%
  mutate(ecoli_status = factor(ecoli_status, levels = c("Negative", "Positive")))   # negative on top, positive at the bottom
print(status_long)

# Green = positive, grey = negative
status_colours <- c("Positive" = "#009E73", "Negative" = "#999999")

plot_status <- ggplot(status_long, aes(x = Treatmentcode, y = pct, fill = ecoli_status)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.4, alpha = 0.85) +
  geom_text(aes(label = label), position = position_stack(vjust = 0.5), size = 4.2, lineheight = 0.9,
            color = "white", fontface = "bold") +
  facet_wrap(~TP, nrow = 1) +
  scale_fill_manual(values = status_colours, breaks = c("Positive", "Negative"),
                    labels = c(expression(paste(italic("E. coli"), " strain positive")),
                               expression(paste(italic("E. coli"), " strain negative")))) +
  scale_y_continuous(limits = c(0, 100.5), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
  labs(title = expression(bold(paste(bolditalic("E. coli"), " strain positive and negative samples"))),
       x = NULL, y = "Samples (%)", fill = NULL) +
  theme_bw(base_size = 16) +
  theme(
    plot.title       = element_text(hjust = 0.5, size = 17),
    axis.text        = element_text(size = 13, color = "black"),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    axis.title       = element_text(size = 18),
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text       = element_text(face = "bold", size = 15),
    panel.spacing    = unit(0.8, "lines"),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor = element_line(color = "grey92", linewidth = 0.2),
    legend.position  = "top",
    legend.text      = element_text(size = 14),
    legend.key.size  = unit(0.6, "cm"))
plot_status

ggsave("Final_Analysis/Fig_ecoli_positive_negative.png",     plot_status, width = 9, height = 7.5, units = "in", dpi = 800)
ggsave("Final_Analysis/PDF/Fig_ecoli_positive_negative.pdf", plot_status, width = 9, height = 7.5, units = "in", device = cairo_pdf)
write_csv(status_long %>% select(Treatmentcode, TP, ecoli_status, n_samples, n_total, pct),
          "Final_Analysis/Fig_ecoli_positive_negative.csv")

#--------------------------------------------------------------
#-------------------------------------------------------------------------------------------------------------------
# ── Section 8 │ E. coli strain positive / negative per arm and time point ────────
# Uses `samples` from Section 7 (one row per sample, strain_abundance = 0 if no strain)

# ── Status per sample ─────────────────────────────────────────────────────────
# Positive = at least one E. coli strain found (abundance > 0); Negative = no strain
strain_status <- samples %>%
  mutate(ecoli_status = factor(ifelse(strain_abundance > 0, "Positive", "Negative"),
                               levels = c("Positive", "Negative")))

table(strain_status$ecoli_status)   # check: 664 positive, 117 negative

# ── Table │ counts and % per arm and time point ───────────────────────────────
status_table <- strain_status %>%
  group_by(Treatmentcode, TP) %>%
  summarise(
    n_total    = n(),
    n_positive = sum(ecoli_status == "Positive"),
    n_negative = sum(ecoli_status == "Negative"),
    .groups = "drop") %>%
  mutate(
    pct_positive = round(100 * n_positive / n_total, 1),
    pct_negative = round(100 * n_negative / n_total, 1),
    Positive     = paste0(n_positive, " (", pct_positive, "%)"),    # e.g. "101 (80.2%)"
    Negative     = paste0(n_negative, " (", pct_negative, "%)"))
print(status_table %>% select(Treatmentcode, TP, n_total, Positive, Negative))

write_csv(status_table, "Final_Analysis/Table_ecoli_positive_negative.csv")

# ── Plot │ stacked bars, positive + negative = 100% ───────────────────────────

# Counts and % per arm, time point and status; label = "n (%)" inside each bar part
status_long <- strain_status %>%
  count(Treatmentcode, TP, ecoli_status, name = "n_samples") %>%
  group_by(Treatmentcode, TP) %>%
  mutate(
    n_total = sum(n_samples),
    pct     = 100 * n_samples / n_total,
    label   = paste0(n_samples, "\n(", round(pct), "%)")) %>%
  ungroup() %>%
  mutate(ecoli_status = factor(ecoli_status, levels = c("Negative", "Positive")))   # negative on top, positive at the bottom
print(status_long)

# Green = positive, grey = negative
status_colours <- c("Positive" = "#009E73", "Negative" = "#999999")

plot_status <- ggplot(status_long, aes(x = Treatmentcode, y = pct, fill = ecoli_status)) +
  geom_col(width = 0.65, color = "black", linewidth = 0.4, alpha = 0.85) +
  geom_text(aes(label = label), position = position_stack(vjust = 0.5), size = 4.2, lineheight = 0.9,
            color = "white", fontface = "bold") +
  facet_wrap(~TP, nrow = 1) +
  scale_fill_manual(values = status_colours, breaks = c("Positive", "Negative"),
                    labels = c(expression(paste(italic("E. coli"), " strain positive")),
                               expression(paste(italic("E. coli"), " strain negative")))) +
  scale_y_continuous(limits = c(0, 100.5), breaks = seq(0, 100, 25), expand = expansion(mult = c(0, 0))) +
  labs(title = expression(bold(paste(bolditalic("E. coli"), " strain positive and negative samples"))),
       x = NULL, y = "Samples (%)", fill = NULL) +
  theme_bw(base_size = 16) +
  theme(
    plot.title       = element_text(hjust = 0.5, size = 17),
    axis.text        = element_text(size = 13, color = "black"),
    axis.text.x      = element_text(angle = 45, hjust = 1),
    axis.title       = element_text(size = 18),
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text       = element_text(face = "bold", size = 15),
    panel.spacing    = unit(0.8, "lines"),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor = element_line(color = "grey92", linewidth = 0.2),
    legend.position  = "top",
    legend.text      = element_text(size = 14),
    legend.key.size  = unit(0.6, "cm"))
plot_status

ggsave("Final_Analysis/Fig_ecoli_positive_negative.png",     plot_status, width = 9, height = 7.5, units = "in", dpi = 800)
ggsave("Final_Analysis/PDF/Fig_ecoli_positive_negative.pdf", plot_status, width = 9, height = 7.5, units = "in", device = cairo_pdf)
write_csv(status_long %>% select(Treatmentcode, TP, ecoli_status, n_samples, n_total, pct),
          "Final_Analysis/Fig_ecoli_positive_negative.csv")

#--------------------------------------------------------------





