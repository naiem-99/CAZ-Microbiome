# ================================================================
# CAZ MICROBIOME — FAMILY-LEVEL ANALYSIS PIPELINE
# Full pipeline | Section-wise
setwd("/Users/mdnaiemhossain/4.Caz-Micro-v4/Family")
#-----------------------------------------------------------------
library(dplyr)
library(ggplot2)
library(scales)
library(grid)
library(stringr)
library(tibble)
library(tidyr)
library(phyloseq)
library(ggalluvial)
library(ggpubr)
library(rstatix)
#-----------------------------------------------------------------
rm(list = ls()); gc()
set.seed(123)
#-----------------------------------------------------------------
# ── Output directory ────────────────────────────────────────────
out_dir <- "/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Age_Group/"
# ── Metadata ────────────────────────────────────────────────────
Merged_Meta <- read.csv("/Users/mdnaiemhossain/4.Caz-Micro-v4/0.Meta_Data/Merged_CAZ_Meta.csv",check.names = FALSE)
# ── Family abundance matrix ──────────────────────────────────────
Caz_Family <- read.csv(
  "/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/family_Bacteria_matrix.csv",
  check.names = FALSE) %>%
  select(-taxonomy_id, -taxonomy_lvl, -contains(".bracken_frac")) %>%
  rename_with(~ gsub("\\.bracken_num", "", .)) %>%
  column_to_rownames("name") %>%
  t() %>%
  as.data.frame() %>%
  rownames_to_column("SampleID") %>%
  mutate(SampleID = str_replace(
    SampleID, "(DS-)(\\d+)$",
    function(x) {
      prefix <- str_match(x, "(DS-)")[, 2]
      num    <- str_match(x, "(\\d+)$")[, 2]
      paste0(prefix, str_pad(num, width = 4, pad = "0"))
    }))


# ── Save processed files ─────────────────────────────────────────
dir.create("/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam",showWarnings = FALSE, recursive = TRUE)
write.csv(Caz_Family, "/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam/Caz_Family_processed.csv",row.names = FALSE)
Merged_Family <- Merged_Meta %>% left_join(Caz_Family, by = "SampleID")
write.csv(Merged_Family,"/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam/Caz_Family_merged.csv",row.names = FALSE)
# ================================================================
# SECTION 2: PHYLOSEQ OBJECT CONSTRUCTION
# ================================================================
# ── Abundance matrix (samples × families) ───────────────────────
Abundence_Matrix_Family <- Caz_Family %>%filter(SampleID %in% Merged_Family$SampleID) %>%column_to_rownames("SampleID") %>%data.matrix()
# ── Metadata (remove known bad sample) ──────────────────────────
Merged_Meta_req_Family <- Merged_Meta %>%filter(SampleID != "12204-DS-0009") %>%column_to_rownames("SampleID")
# ── Match sample order (CRITICAL) ───────────────────────────────
Abundence_Matrix_Family <- Abundence_Matrix_Family[rownames(Merged_Meta_req_Family), , drop = FALSE]
# ── Build phyloseq components ────────────────────────────────────
OTU_Family  <- otu_table(Abundence_Matrix_Family, taxa_are_rows = FALSE)
META_Family  <- sample_data(Merged_Meta_req_Family)
tax_family   <- data.frame(Family = colnames(Abundence_Matrix_Family))
rownames(tax_family) <- colnames(Abundence_Matrix_Family)
tax_family   <- tax_table(as.matrix(tax_family))
# ── Assemble + filter ────────────────────────────────────────────
Physeq_family <- phyloseq(OTU_Family, META_Family, tax_family)
Physeq_family <- prune_samples(sample_sums(Physeq_family) > 0,Physeq_family)
Physeq_family <- prune_taxa(taxa_sums(Physeq_family) > 0,Physeq_family)
# ── Save ─────────────────────────────────────────────────────────
saveRDS(Physeq_family,"/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam/Physeq_family.rds")

Physeq_family <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Family/Processed_File_Fam/Physeq_family.rds")
# ================================================================
# SECTION 3: STACKED BAR PLOTS — BY AGE GROUP
# ================================================================
# ── Consistent colour palette ────────────────────────────────────
family_colors <- c(
  "Bifidobacteriaceae" = "#8DD3C7",
  "Oscillospiraceae"   = "#FFFFB3",
  "Prevotellaceae"     = "#BEBADA",
  "Lachnospiraceae"    = "#FB8072",
  "Coriobacteriaceae"  = "#80B1D3",
  "Corynebacteriaceae" = "#FDB462",
  "Enterobacteriaceae" = "#B3DE69",
  "Peptoniphilaceae"   = "#FCCDE5",
  "Lactobacillaceae"   = "#D9D9D9",
  "Streptococcaceae"   = "#BC80BD",
  "Others"             = "#CCEBC5")

topN <- 10
# ── Helper: make stacked bar from a phyloseq subset ──────────────
make_stacked_bar <- function(ps_sub, age_label) {
  
  ps_ra <- transform_sample_counts(ps_sub, function(x) x / sum(x))
  
  top_fam <- ps_ra %>%
    psmelt() %>%
    group_by(Family) %>%
    summarise(Abundance = sum(Abundance), .groups = "drop") %>%
    arrange(desc(Abundance)) %>%
    mutate(aggFamily = as.factor(
      case_when(row_number() <= topN ~ Family,
                TRUE ~ "Others"))) %>%
    select(Family, aggFamily) %>%
    head(n = topN + 1)
  
  plot_data <- ps_ra %>%
    psmelt() %>%
    inner_join(top_fam, by = "Family") %>%
    aggregate(Abundance ~ TP + aggFamily + Treatmentcode,
              data = ., FUN = mean) %>%
    mutate(Treatmentcode = factor(Treatmentcode,
                                  levels = c("Placebo", "Azithromycin"))) %>%
    rename(Family = aggFamily)
  
  plot_data$Family <- factor(
    plot_data$Family,
    levels = plot_data %>%
      group_by(Family) %>%
      summarise(total = sum(Abundance), .groups = "drop") %>%
      arrange(desc(total)) %>%
      pull(Family))
  
  ggplot(plot_data,
         aes(x = Treatmentcode, y = Abundance, fill = Family)) +
    geom_bar(stat = "identity", position = "fill",
             width = 0.9, color = "black", linewidth = 0.1) +
    facet_grid(~TP, scales = "fixed", space = "fixed") +
    scale_y_continuous(
      labels = percent_format(accuracy = 1),
      expand = c(0, 0)) +
    scale_x_discrete(expand = c(0, 0)) +
    scale_fill_manual(values = family_colors) +
    labs(title = sprintf("Family-Level Microbial Composition (%s)", age_label),
         x = "", y = "Relative Abundance (%)", fill = "Family") +
    theme_classic(base_size = 14) +
    theme(
      panel.spacing.x  = unit(0.4, "lines"),
      axis.text.x      = element_text(angle = 45, hjust = 1),
      strip.background = element_rect(fill = "grey90", color = NA),
      strip.text       = element_text(face = "bold"),
      plot.title       = element_text(hjust = 0.5, face = "bold"),
      legend.position  = "right",
      legend.title     = element_text(face = "bold"))
}

# ── 3a: Age 1–4 years ────────────────────────────────────────────
ps_1_4 <- subset_samples(Physeq_family,
                         Type == "Unique" & Age_Group == "1-4 years")
bar_1_4 <- make_stacked_bar(ps_1_4, "1-4 yrs")
bar_1_4

ggsave(file.path(out_dir, "Family_stacked_bar_1_4.png"),plot = bar_1_4, width = 8.5, height = 8, dpi = 800)

# ── 3b: Age ≥5 years ─────────────────────────────────────────────
ps_5plus <- subset_samples(Physeq_family,
                           Type == "Unique" & Age_Group == ">=5 years")
bar_5plus <- make_stacked_bar(ps_5plus, ">=5 yrs")
bar_5plus

ggsave(file.path(out_dir, "Family_stacked_bar_5plus.png"),
       plot = bar_5plus, width = 8.5, height = 8, dpi = 800)

# ================================================================
# SECTION 4: ENTEROBACTERIACEAE RELATIVE ABUNDANCE — BOXPLOT
# ================================================================

# ── Melt Enterobacteriaceae data ─────────────────────────────────
Unique_Sam_Phy_TC <- subset_samples(Physeq_family, Type == "Unique") %>%
  transform_sample_counts(function(x) x / sum(x))

df_entero <- Unique_Sam_Phy_TC %>%
  psmelt() %>%
  filter(Family == "Enterobacteriaceae") %>%
  mutate(
    Treatmentcode = factor(Treatmentcode,
                           levels = c("Placebo", "Azithromycin")),
    TP            = factor(TP,
                           levels = c("D-01", "D-04", "D-180")),
    Age_Group     = factor(Age_Group,
                           levels = c("1-4 years", ">=5 years")))

# ── Wilcoxon test ────────────────────────────────────────────────
stat_entero <- df_entero %>%
  group_by(TP, Age_Group) %>%
  wilcox_test(Abundance ~ Treatmentcode) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance() %>%
  add_xy_position(x = "Age_Group", dodge = 1)

# ── Plot ─────────────────────────────────────────────────────────
p_entero <- ggplot(df_entero,
                   aes(x = Age_Group, y = Abundance,
                       fill = Treatmentcode)) +
  geom_boxplot(
    width        = 0.6,
    outlier.shape = NA,
    color        = "black",
    alpha        = 0.5,
    position     = position_dodge(0.7)) +
  geom_jitter(
    aes(fill = Treatmentcode),
    color    = "black",
    size     = 1.5,
    alpha    = 0.75,
    shape    = 21,
    stroke   = 0.3,
    position = position_jitterdodge(
      jitter.width = 0.12,
      dodge.width  = 0.7)) +
  facet_wrap(~TP, nrow = 1) +
  scale_fill_manual(
    values = c("Placebo"      = "#4DBBD5",
               "Azithromycin" = "#DA70D6")) +
  stat_pvalue_manual(
    stat_entero,
    label         = "p.adj.signif",
    tip.length    = 0.01,
    hide.ns       = FALSE,
    size          = 3.5,
    step.increase = 0.08) +
  labs(x     = "Age Group",
       y     = "Relative Abundance",
       title = "Enterobacteriaceae Relative Abundance (Age Group)") +
  theme_bw(base_size = 12) +
  theme(
    panel.spacing    = unit(0.8, "lines"),
    axis.text.x      = element_text(angle = 45, hjust = 1, size = 10),
    axis.text.y      = element_text(size = 10),
    axis.title       = element_text(size = 11),
    strip.background = element_rect(fill = "grey90", color = "black"),
    strip.text       = element_text(face = "bold", size = 11),
    plot.title       = element_text(hjust = 0.5, face = "bold", size = 12),
    legend.position  = "top",
    legend.title     = element_blank(),
    legend.text      = element_text(size = 10),
    panel.grid.major = element_line(color = "grey85", linewidth = 0.4),
    panel.grid.minor = element_line(color = "grey92", linewidth = 0.2))

p_entero

ggsave(file.path(out_dir, "Enterobacteriaceae_boxplot_age.png"),
       plot = p_entero, width = 5.5, height = 6, dpi = 800)


# ================================================================
# SECTION 5: ALLUVIAL / FLOW PLOTS — BY AGE GROUP
# ================================================================

# ── Helper: build alluvial plot data from phyloseq subset ─────────
make_alluvial_data <- function(ps_sub, topN = 10) {
  
  ps_ra <- transform_sample_counts(ps_sub, function(x) x / sum(x)) %>%
    prune_taxa(taxa_sums(.) > 0, .)
  
  top_fam <- ps_ra %>%
    psmelt() %>%
    group_by(Family) %>%
    summarise(Abundance = sum(Abundance), .groups = "drop") %>%
    arrange(desc(Abundance)) %>%
    mutate(aggFamily = if_else(row_number() <= topN, as.character(Family), "Others")) %>%
       select(Family, aggFamily)
  
  ps_ra %>%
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
}

# ── Helper: build alluvial ggplot ─────────────────────────────────
make_alluvial_plot <- function(plot_df, title_text) {
  
  family_order <- plot_df %>%
    group_by(Family) %>%
    summarise(total = sum(Abundance), .groups = "drop") %>%
    arrange(desc(total)) %>%
    pull(Family)
  family_order <- c(family_order[family_order != "Others"], "Others")
  
  plot_df$Family <- factor(plot_df$Family, levels = family_order)
  
  ggplot(plot_df,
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
    #labs(x = NULL, y = "Relative Abundance", title = title_text) +
    labs(x = NULL, y = NULL, title = title_text) +
    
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
      legend.position   = "none",
      #legend.position   = "right",
      
      legend.title      = element_text(face = "bold", size = 10.5),
      legend.text       = element_text(size = 9, face = "italic"),
      legend.key.size   = unit(4.5, "mm"),
      legend.key        = element_rect(color = "white",
                                       linewidth = 0.3),
      legend.spacing.y  = unit(1, "mm"),
      legend.margin     = margin(l = 6),
      plot.margin       = margin(12, 10, 10, 10))
}

# ── 5a: Age 1–4 years ────────────────────────────────────────────
plot_data_1_4  <- make_alluvial_data(ps_1_4)
alluvial_1_4   <- make_alluvial_plot(plot_data_1_4,"Family Level Relative Abundance (1- 4 years)")
alluvial_1_4
ggsave(file.path(out_dir, "Family_alluvial_1_4.png"),plot = alluvial_1_4, width = 7.5, height = 8, dpi = 900)
ggsave(file.path(out_dir, "Family_alluvial_1_4.pdf"),plot = alluvial_1_4, width = 7.5, height = 8)

# ── 5b: Age ≥5 years ─────────────────────────────────────────────
plot_data_5plus <- make_alluvial_data(ps_5plus)

alluvial_5plus  <- make_alluvial_plot(plot_data_5plus,"Family Level Relative Abundance (>=5 years)")

alluvial_5plus

ggsave(file.path(out_dir, "Family_alluvial_5plus.png"),plot = alluvial_5plus, width = 7.5, height = 8, dpi = 900)

ggsave(file.path(out_dir, "Family_alluvial_5plus.pdf"),plot = alluvial_5plus, width = 7.5, height = 8)


#------------------------------ 2nd try--------------
## =====================================================================
## Flattened version — same logic as make_alluvial_data()/make_alluvial_plot(),
## but inlined directly for each age group (no function definitions).
## =====================================================================

## ---------------------------------------------------------------
## 5a: Age 1-4 years
## ---------------------------------------------------------------

# -- data prep (was make_alluvial_data(ps_1_4)) --
ps_ra_1_4 <- transform_sample_counts(ps_1_4, function(x) x / sum(x)) %>%
  prune_taxa(taxa_sums(.) > 0, .)

top_fam_1_4 <- ps_ra_1_4 %>%
  psmelt() %>%
  group_by(Family) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  arrange(desc(Abundance)) %>%
  mutate(aggFamily = if_else(row_number() <= 10, as.character(Family), "Others")) %>%
  select(Family, aggFamily)

plot_data_1_4 <- ps_ra_1_4 %>%
  psmelt() %>%
  inner_join(top_fam_1_4, by = "Family") %>%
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

# -- plot build (was make_alluvial_plot(plot_data_1_4, title)) --
family_order_1_4 <- plot_data_1_4 %>%
  group_by(Family) %>%
  summarise(total = sum(Abundance), .groups = "drop") %>%
  arrange(desc(total)) %>%
  pull(Family)
family_order_1_4 <- c(family_order_1_4[family_order_1_4 != "Others"], "Others")

plot_data_1_4$Family <- factor(plot_data_1_4$Family, levels = family_order_1_4)

alluvial_1_4 <- ggplot(plot_data_1_4,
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
                    breaks = family_order_1_4, name = "Family") +
  labs(x = NULL, y = "Relative Abundance",
       title = "Family Level Relative Abundance \u2014 Age: 1\u20134 years") +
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

alluvial_1_4

ggsave(file.path(out_dir, "Family_alluvial_1_4.png"), plot = alluvial_1_4, width = 7.5, height = 8, dpi = 900)
ggsave(file.path(out_dir, "Family_alluvial_1_4.pdf"), plot = alluvial_1_4, width = 7.5, height = 8)



## ---------------------------------------------------------------
## 5b: Age >=5 years
## ---------------------------------------------------------------

# -- data prep (was make_alluvial_data(ps_5plus)) --
ps_ra_5plus <- transform_sample_counts(ps_5plus, function(x) x / sum(x)) %>%
  prune_taxa(taxa_sums(.) > 0, .)

top_fam_5plus <- ps_ra_5plus %>%
  psmelt() %>%
  group_by(Family) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  arrange(desc(Abundance)) %>%
  mutate(aggFamily = if_else(row_number() <= 10, as.character(Family), "Others")) %>%
  select(Family, aggFamily)

plot_data_5plus <- ps_ra_5plus %>%
  psmelt() %>%
  inner_join(top_fam_5plus, by = "Family") %>%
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

# -- plot build (was make_alluvial_plot(plot_data_5plus, title)) --
family_order_5plus <- plot_data_5plus %>%
  group_by(Family) %>%
  summarise(total = sum(Abundance), .groups = "drop") %>%
  arrange(desc(total)) %>%
  pull(Family)
family_order_5plus <- c(family_order_5plus[family_order_5plus != "Others"], "Others")

plot_data_5plus$Family <- factor(plot_data_5plus$Family, levels = family_order_5plus)

alluvial_5plus <- ggplot(plot_data_5plus,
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
                    breaks = family_order_5plus, name = "Family") +
  labs(x = NULL, y = "Relative Abundance",
       title = "Family Level Relative Abundance \u2014 Age: \u22655 years") +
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

alluvial_5plus

ggsave(file.path(out_dir, "Family_alluvial_5plus.png"), plot = alluvial_5plus, width = 7.5, height = 8, dpi = 900)
ggsave(file.path(out_dir, "Family_alluvial_5plus.pdf"), plot = alluvial_5plus, width = 7.5, height = 8)

#--------------------------------------------------

# ================================================================
# SECTION 6: FAMILY LINE GRAPH — TOP 10 OVERALL + WILCOXON
# ================================================================

se <- function(x) sd(x, na.rm = TRUE) / sqrt(sum(!is.na(x)))

# ── Relative abundance ───────────────────────────────────────────
Physeq_family_RA <- Physeq_family %>%transform_sample_counts(function(x) x / sum(x)) %>%prune_taxa(taxa_sums(.) > 0, .)

df_melt <- Physeq_family_RA %>% psmelt()

# ── Top 10 families ──────────────────────────────────────────────
top10_families <- c("Bifidobacteriaceae", "Oscillospiraceae",  "Prevotellaceae",
  "Lachnospiraceae",    "Coriobacteriaceae", "Corynebacteriaceae",
  "Enterobacteriaceae", "Peptoniphilaceae",  "Lactobacillaceae",
  "Streptococcaceae")

# ── Filter + recode ──────────────────────────────────────────────
df_raw <- df_melt %>%
  filter(Family %in% top10_families) %>%
  mutate(
    TP            = factor(TP, levels = c("D-01", "D-04", "D-180")),
    Treatmentcode = factor(Treatmentcode,
                           levels = c("Placebo", "Azithromycin")),
    Family        = factor(Family, levels = top10_families),
    Abundance_pct = Abundance * 100)

# ── Mean ± SE ────────────────────────────────────────────────────
df_top10 <- df_raw %>%
  group_by(Family, TP, Treatmentcode) %>%
  summarise(
    mean_pct = mean(Abundance, na.rm = TRUE) * 100,
    se_pct   = se(Abundance) * 100,
    .groups  = "drop")

# ── Wilcoxon per Family × Timepoint ──────────────────────────────
stat_test <- df_raw %>%
  group_by(Family, TP) %>%
  wilcox_test(Abundance ~ Treatmentcode) %>%
  adjust_pvalue(method = "BH") %>%
  add_significance("p.adj") %>%
  ungroup()

print(stat_test %>%select(Family, TP, p, p.adj, p.adj.signif) %>%arrange(p.adj))

# ── Star label positions ─────────────────────────────────────────
panel_max <- df_top10 %>%
  group_by(Family, TP) %>%
  summarise(panel_top = max(mean_pct + se_pct, na.rm = TRUE),
            .groups = "drop")

stat_labels <- stat_test %>%left_join(panel_max, by = c("Family", "TP")) %>%mutate(y_star = panel_top * 1.08)

# ── Family line colour palette ───────────────────────────────────
line_colors <- c(
  "Bifidobacteriaceae" = "#8DD3C7",
  "Oscillospiraceae"   = "#BFBF00",
  "Prevotellaceae"     = "#BEBADA",
  "Lachnospiraceae"    = "#FB8072",
  "Coriobacteriaceae"  = "#80B1D3",
  "Corynebacteriaceae" = "#FDB462",
  "Enterobacteriaceae" = "#6DB33F",
  "Peptoniphilaceae"   = "#F4A4C0",
  "Lactobacillaceae"   = "#999999",
  "Streptococcaceae"   = "#BC80BD")

# ── Plot ─────────────────────────────────────────────────────────
p_line <- ggplot(df_top10,
                 aes(x = TP, y = mean_pct,
                     color = Treatmentcode,
                     group = Treatmentcode)) +
  
  geom_errorbar(
    aes(ymin = mean_pct - se_pct,
        ymax = mean_pct + se_pct),
    width     = 0.08,
    linewidth = 0.7,
    alpha     = 0.6) +
  
  geom_line(linewidth = 1.3) +
  geom_point(size = 2.5) +
  
  geom_text(
    data        = stat_labels %>% filter(p.adj.signif != "ns"),
    aes(x = TP, y = y_star, label = p.adj.signif),
    inherit.aes = FALSE,
    size        = 8,
    fontface    = "bold",
    color       = "black",
    vjust       = 0) +
  
  geom_text(
    data        = stat_labels %>% filter(p.adj.signif == "ns"),
    aes(x = TP, y = y_star, label = p.adj.signif),
    inherit.aes = FALSE,
    size        = 8,
    fontface    = "plain",
    color       = "black",
    vjust       = 0) +
  
  facet_wrap(~Family, ncol = 5, scales = "free_y") +
  
  scale_y_continuous(
    breaks = pretty_breaks(n = 4),
    labels = function(x) sprintf("%.2f%%", x),
    expand = expansion(mult = c(0.02, 0.20))) +
  
  scale_color_manual(
    values = c("Placebo"      = "#4DBBD5",
               "Azithromycin" = "#E64B35")) +
  
  labs(x = "Timepoint", y = "Relative Abundance (%)") +
  
  theme_bw(base_size = 17) +
  theme(
    panel.border       = element_rect(color = "black", fill = NA,
                                      linewidth = 0.8),
    panel.grid.major.y = element_line(color    = "grey80",
                                      linetype = "dashed",
                                      linewidth = 0.5),
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank(),
    strip.background   = element_rect(fill  = "white",
                                      color = "black"),
    strip.text         = element_text(face  = "bold.italic",
                                      size  = 17,
                                      color = "black"),
    axis.text.x        = element_text(color = "black", size = 16),
    axis.text.y        = element_text(color = "black", size = 16),
    axis.title.x       = element_text(face  = "bold", size = 18),
    axis.title.y       = element_text(face  = "bold", size = 16),
    legend.title       = element_blank(),
    legend.position    = "top",
    legend.text        = element_text(size = 17),
    legend.key.width   = unit(1.8, "cm"),
    plot.title         = element_text(hjust = 0.5, face = "bold",
                                      size  = 18))

p_line

ggsave(file.path(out_dir, "Family_linegraph_top10_overall.png"),plot = p_line, width = 22, height = 10, dpi = 800, bg = "white")

write.csv(stat_test %>%select(Family, TP, group1, group2, n1, n2,statistic, p, p.adj, p.adj.signif),
                     file.path(out_dir, "Wilcox_top10_families_overall.csv"),row.names = FALSE)


#--------------------------------------------------------------------------------------------------------



















# ================================================================
# SECTION 7: STACKED AREA PLOTS — BY AGE GROUP
# ================================================================

# ── NPG colour palette for area plots ────────────────────────────
area_colors <- c(
  "Bifidobacteriaceae" = "#4DBBD5",
  "Oscillospiraceae"   = "#E64B35",
  "Prevotellaceae"     = "#00A087",
  "Lachnospiraceae"    = "#3C5488",
  "Coriobacteriaceae"  = "#F39B7F",
  "Corynebacteriaceae" = "#8491B4",
  "Enterobacteriaceae" = "#DC0000",
  "Peptoniphilaceae"   = "#91D1C2",
  "Lactobacillaceae"   = "#7E6148",
  "Streptococcaceae"   = "#B09C85",
  "Others"             = "#D9D9D9")

# ── Helper: build area plot data ─────────────────────────────────
make_area_data <- function(ps_sub, topN = 10) {
  
  ps_ra <- transform_sample_counts(ps_sub, function(x) x / sum(x)) %>%
    prune_taxa(taxa_sums(.) > 0, .)
  
  top_fam <- ps_ra %>%
    psmelt() %>%
    group_by(Family) %>%
    summarise(TotalAbundance = sum(Abundance, na.rm = TRUE),
              .groups = "drop") %>%
    arrange(desc(TotalAbundance)) %>%
    slice_head(n = topN) %>%
    pull(Family)
  
  ps_ra %>%
    psmelt() %>%
    mutate(
      Family = as.character(Family),
      Family = ifelse(is.na(Family) | Family == "",
                      "Unclassified", Family),
      Family = ifelse(Family %in% top_fam, Family, "Others")) %>%
    group_by(TP, Treatmentcode, Family) %>%
    summarise(MeanAbundance = mean(Abundance, na.rm = TRUE),
              .groups = "drop") %>%
    group_by(TP, Treatmentcode) %>%
    mutate(MeanAbundance = MeanAbundance / sum(MeanAbundance,
                                               na.rm = TRUE)) %>%
    ungroup() %>%
    complete(TP, Treatmentcode, Family,
             fill = list(MeanAbundance = 0)) %>%
    mutate(
      TP = factor(TP,
                  levels = c("D-01", "D-04", "D-180"),
                  labels = c("Day 1", "Day 4", "Day 180")),
      Treatmentcode = factor(Treatmentcode,
                             levels = c("Placebo", "Azithromycin"),
                             labels = c("Placebo", "AZM")),
      TimeNum = case_when(
        TP == "Day 1"   ~ 1,
        TP == "Day 4"   ~ 2,
        TP == "Day 180" ~ 3))
}

# ── Helper: build area ggplot ─────────────────────────────────────

make_area_plot <- function(plot_df, title_text) {
  
  fam_order <- names(area_colors)[
    names(area_colors) %in% unique(as.character(plot_df$Family))]
  plot_df$Family <- factor(plot_df$Family, levels = fam_order)
  
  ggplot(plot_df,
         aes(x = TimeNum, y = MeanAbundance,
             fill = Family, group = Family)) +
    geom_area(position  = "stack",
              color     = "white",
              linewidth = 0.30,
              alpha     = 0.98) +
    facet_wrap(~Treatmentcode, ncol = 1,
               strip.position = "right") +
    scale_x_continuous(
      breaks = c(1, 2, 3),
      labels = c("Day 1", "Day 4", "Day 180"),
      limits = c(1, 3), expand = c(0, 0)) +
    scale_y_continuous(
      limits = c(0, 1),
      breaks = seq(0, 1, 0.25),
      labels = percent_format(accuracy = 1),
      expand = c(0, 0)) +
    scale_fill_manual(values = area_colors,
                      breaks = fam_order, name = "Family") +
    labs(title = title_text, x = NULL, y = "Relative Abundance") +
    theme_classic(base_size = 13) +
    theme(
      plot.title        = element_text(size = 16, face = "bold",
                                       hjust = 0,
                                       margin = margin(b = 8)),
      strip.background  = element_rect(fill = "#F2F2F2",
                                       color = "black",
                                       linewidth = 0.8),
      strip.text        = element_text(size = 12, face = "bold",
                                       color = "black", angle = 270),
      strip.placement   = "outside",
      panel.border      = element_rect(color = "black", fill = NA,
                                       linewidth = 0.75),
      panel.background  = element_rect(fill = "white", color = NA),
      plot.background   = element_rect(fill = "white", color = NA),
      axis.title.y      = element_text(size = 12, face = "bold",
                                       margin = margin(r = 8)),
      axis.text.x       = element_text(size = 11, face = "bold",
                                       color = "black",
                                       margin = margin(t = 4)),
      axis.text.y       = element_text(size = 10, color = "black"),
      axis.ticks        = element_line(color = "black",
                                       linewidth = 0.45),
      axis.ticks.length = unit(2.5, "pt"),
      panel.spacing     = unit(0.45, "cm"),
      legend.position   = "right",
      legend.title      = element_text(size = 11, face = "bold"),
      legend.text       = element_text(size = 10, face = "italic"),
      legend.key.size   = unit(5.2, "mm"),
      legend.key        = element_rect(color = NA, fill = NA),
      legend.spacing.y  = unit(1.2, "mm"),
      legend.margin     = margin(l = 8),
      plot.margin       = margin(12, 14, 12, 12)) +
    guides(fill = guide_legend(
      ncol = 1, reverse = FALSE,
      override.aes = list(linewidth = 0, alpha = 1, color = NA)))
}

# ── 7a: Age 1–4 years ────────────────────────────────────────────
area_data_1_4  <- make_area_data(ps_1_4)

area_plot_1_4  <- make_area_plot(area_data_1_4,
  "Family-level Relative Abundance \u2014 Age 1\u20134 years")

area_plot_1_4

ggsave(file.path(out_dir, "Family_area_plot_1_4.png"),
       plot = area_plot_1_4, width = 8.5, height = 8,
       dpi = 800, bg = "white")
ggsave(file.path(out_dir, "Family_area_plot_1_4.pdf"),
       plot = area_plot_1_4, width = 8.5, height = 8)

# ── 7b: Age ≥5 years ─────────────────────────────────────────────
area_data_5plus <- make_area_data(ps_5plus)


area_plot_5plus <- make_area_plot(area_data_5plus,"Family-level Relative Abundance \u2014 Age \u22655 years")

area_plot_5plus

ggsave(file.path(out_dir, "Family_area_plot_5plus.png"),
       plot = area_plot_5plus, width = 8.5, height = 8,
       dpi = 800, bg = "white")
ggsave(file.path(out_dir, "Family_area_plot_5plus.pdf"),
       plot = area_plot_5plus, width = 8.5, height = 8)
#--------------------------------------------------------------------

