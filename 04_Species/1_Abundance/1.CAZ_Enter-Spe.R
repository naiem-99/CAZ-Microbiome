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
library(ggpubr)
library(ggplot2)
library(ggpubr)
library(rstatix)
library(scales)
library(dplyr)
#https://rpubs.com/cly/compare2condition_independent
#===========================================================================
list.files()
rm(list = ls());gc()
#---------------------------------------Filter and Save PHYLOSEQ----------------------------------------------
#==========================================================================================
Physeq_Species_LF <- readRDS("/Users/mdnaiemhossain/4.Caz-Micro-v4/Species/Processed_File_Species/Physeq_Species_LF.rds")
#-----------------------------------------------------------------------------------------

# Common Enterobacteriaceae gut species (top by mean relative abundance,
# from prior ranking of Physeq_Species_TC — see

Gut_Enter_Species <- c(
  "Escherichia coli",
  "Klebsiella pneumoniae",
  "Salmonella enterica",
  "Leclercia adecarboxylata",
  "Enterobacter hormaechei",
  "Klebsiella quasipneumoniae",
  "Shigella flexneri",
  "Escherichia albertii",
  "Escherichia fergusonii",
  "Enterobacter cloacae",
  "Shigella dysenteriae",
  "Klebsiella variicola")


Relative_Ab_Common_Entero_Bacr <- Physeq_Species_LF %>%
  filter(Species %in% Gut_Enter_Species) %>%
  mutate(Species       = factor(Species, levels = Gut_Enter_Species),
         TP            = factor(TP, levels = c("D-01", "D-04", "D-180")),
         Treatmentcode = factor(Treatmentcode, levels = c("Placebo", "Azithromycin")))


#===========================================================================
# Mean relative abundance per Species x TP x Treatmentcode
#===========================================================================
df_mean_common <- Relative_Ab_Common_Entero_Bacr %>%
  group_by(Species, TP, Treatmentcode) %>%
  summarise(MeanRelAbund = mean(Abundance, na.rm = TRUE),
            SEAbund      = sd(Abundance, na.rm = TRUE) / sqrt(n()),
           .groups = "drop")

write.csv(df_mean_common, "Common_Enterobacteriaceae_MeanRelAbund_by_TP_Treatment.csv",row.names = FALSE)

#===========================================================================
# Plot — common Enterobacteriaceae species, faceted, mean relative
# abundance across TP, colored by Treatmentcode
#===========================================================================
p_common_entero <- ggplot(df_mean_common, aes(x = TP, y = MeanRelAbund,
                                              color = Treatmentcode, group = Treatmentcode)) +
  geom_line(linewidth = 0.7, position = position_dodge(0.15)) +
  geom_point(size = 2, position = position_dodge(0.15)) +
  geom_errorbar(aes(ymin = MeanRelAbund - SEAbund, ymax = MeanRelAbund + SEAbund),
                width = 0.15, position = position_dodge(0.15)) +
  facet_wrap(~Species, scales = "free_y", ncol = 4) +
  scale_color_manual(values = c("Placebo" = "#D85A30", "Azithromycin" = "#1D9E75")) +
  labs(x = NULL,y = "Mean relative abundance",color = "Treatment") +
  theme_bw(base_size = 12) +
  theme(
    strip.text       = element_text(size = 11, face = "italic"),
    axis.text.x      = element_text(size = 10, angle = 0),
    axis.text.y      = element_text(size = 9),
    legend.text      = element_text(size = 12),
    legend.title     = element_text(size = 13),
    panel.grid.minor = element_blank())

print(p_common_entero)
ggsave("Common_Enterobacteriaceae_MeanAbund_TP_Treatment.png",
       p_common_entero, width = 14, height = 10, dpi = 600)

#==========================================================
#-----------------load packages----------------------------------------------------
library(dplyr)
library(tidyr)
library(flextable)   # install.packages("flextable") if not already installed
library(officer)     # install.packages("officer") if not already installed

#===========================================================================
# STEP 1: Read the mean relative abundance CSV produced earlier
#===========================================================================
df <- read.csv("Common_Enterobacteriaceae_MeanRelAbund_by_TP_Treatment.csv")

# convert proportion -> percent, rounded to 3 decimals
df <- df %>% mutate(PctAbund = round(MeanRelAbund * 100, 3))

#===========================================================================
# STEP 2: Pivot long -> wide: one row per species, one column per
# Treatment x Timepoint combination (matches the reference table layout)
#===========================================================================
df_wide <- df %>%
  mutate(
    ColLabel = paste0(ifelse(Treatmentcode == "Placebo", "Placebo", "AZM"),
                      "/", gsub("D-0?", "D", TP))   # "D-01" -> "D1", "D-180" -> "D180"
  ) %>%
  select(Species, ColLabel, PctAbund) %>%
  pivot_wider(names_from = ColLabel, values_from = PctAbund)

# fix species row order (top-to-bottom, matching the ranking used earlier)
species_order <- c(
  "Escherichia coli", "Klebsiella pneumoniae", "Salmonella enterica",
  "Leclercia adecarboxylata", "Enterobacter hormaechei", "Klebsiella quasipneumoniae",
  "Shigella flexneri", "Escherichia albertii", "Escherichia fergusonii",
  "Enterobacter cloacae", "Shigella dysenteriae", "Klebsiella variicola"
)
df_wide <- df_wide[match(species_order, df_wide$Species), ]

# fix column order (Placebo D1/D4/D180, then AZM D1/D4/D180)
col_order <- c("Species", "Placebo/D1", "Placebo/D4", "Placebo/D180",
               "AZM/D1", "AZM/D4", "AZM/D180")
df_wide <- df_wide[, col_order]

#===========================================================================
# STEP 3: Build the flextable
#===========================================================================
ft <- flextable(df_wide) %>%
  set_header_labels(
    Species = "Relative abundance (%) of major species from Enterobacteriaceae family"
  ) %>%
  italic(j = "Species", italic = TRUE, part = "body") %>%           # italicize species names
  align(align = "center", j = 2:7, part = "all") %>%                 # center numeric columns + their headers
  align(align = "left", j = 1, part = "all") %>%                     # left-align species column
  bold(part = "header") %>%
  bg(bg = "#D9D9D9", part = "header") %>%                            # grey header shading
  colformat_double(j = 2:7, digits = 3) %>%                          # force 3 decimal places
  border_outer(border = fp_border(color = "black", width = 1)) %>%
  border_inner_h(border = fp_border(color = "black", width = 0.5)) %>%
  border_inner_v(border = fp_border(color = "black", width = 0.5)) %>%
  width(j = 1, width = 2.4) %>%
  width(j = 2:7, width = 0.9) %>%
  fontsize(size = 10, part = "all")

ft  # preview in RStudio Viewer

#===========================================================================
# STEP 4: Export to a Word document
#===========================================================================
doc <- read_docx() %>%
  body_add_par("Relative Abundance of Common Enterobacteriaceae Species", style = "heading 1") %>%
  body_add_par("Mean relative abundance (%) by treatment arm and timepoint",
               style = "Normal") %>%
  body_add_flextable(ft)

print(doc, target = "Enterobacteriaceae_RelAbund_Table.docx")


#==========================================================================
