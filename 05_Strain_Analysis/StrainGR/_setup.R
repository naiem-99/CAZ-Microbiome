#title:  _setup.R | shared paths, packages, constants and helpers
#study:  CAZ trial - gut E. coli strains (StrainGE: StrainGST + StrainGR),
#        Placebo vs single-dose Azithromycin, stool at D-01, D-04 and D-180
#use:    every analysis script starts with  source("R/_setup.R")
#        (run from the 1.TRAIL_02 folder; run_all.R does this for you)
#
# Original input files are only READ. Every output goes into 1.TRAIL_02.


# ── 1 │ Packages ───────────────────────────────────────────────────────────────
suppressPackageStartupMessages({
  library(data.table)   # fast tables
  library(ggplot2)      # figures
})
options(datatable.print.nrows = 20, width = 120)
set.seed(20261204)      # permutations and jitter are reproducible


# ── 2 │ Paths ──────────────────────────────────────────────────────────────────
ROOT   <- "/Users/mdnaiemhossain/4.Caz-Micro-v4"
STRAIN <- file.path(ROOT, "Species/1.Strain_Analysis")

IN <- list(
  gr_master     = file.path(STRAIN, "2.Strain_GR/straingr_files/straingr_master_662.tsv"),
  gr_summary    = file.path(STRAIN, "2.Strain_GR/straingr_files/straingr_sample_summary_662.tsv"),
  gr_ref_freq   = file.path(STRAIN, "2.Strain_GR/straingr_files/straingr_reference_frequency.tsv"),
  gr_incomplete = file.path(STRAIN, "2.Strain_GR/straingr_files/straingr_incomplete_samples.tsv"),
  gst_calls     = file.path(STRAIN, "1.StrainGE_output/straingst_master.csv"),
  gst_detection = file.path(STRAIN, "1.StrainGE_output/sample_detection_summary.csv"),
  ref_names     = file.path(STRAIN, "1.StrainGE_output/2. Reference_strain_names/Reference_strain_names.csv"),
  species       = file.path(STRAIN, "2.Strain_GR/Caz_Species_merged.csv"),
  metadata      = file.path(ROOT,   "0.Meta_Data/Merged_CAZ_Meta.csv")
)

OUT <- list(R = "R", plots = "Plots", diag = "Plots/Diagnostics",
            tables = "Tables", reports = "Reports")


# ── 3 │ Study constants ────────────────────────────────────────────────────────
TP_MAP     <- c("D-01" = "D1", "D-04" = "D4", "D-180" = "D180")   # metadata TP -> short label
TP_LEVELS  <- c("D1", "D4", "D180")
TP_DAY     <- c(D1 = 1, D4 = 4, D180 = 180)                         # nominal study day
ARM_LEVELS <- c("Placebo", "Azithromycin")

# Within-host intervals: t1 -> t2
INTERVALS <- data.table(interval = c("D1-D4", "D4-D180", "D1-D180"),
                        t1 = c("D1", "D4", "D1"), t2 = c("D4", "D180", "D180"))

# Detection limit (DL) used to decide whether a NON-detection is informative.
# 0.1x is about the lowest coverage at which StrainGR saw any strain in these data
# (2.5th percentile of detected-strain coverage, see 00_analysis_parameters.csv);
# 0.2x adds a two-fold safety margin; 0.5x is the conservative sensitivity value.
DL_PRIMARY <- 0.2
DL_SENS    <- c(0.1, 0.2, 0.5)

# Coverage needed before SNP-based summary metrics are compared between samples
# (snpPct falls with coverage; see script 01). Sensitivity: 0.5x and 2x.
COV_SNP_PRIMARY <- 1
COV_SNP_SENS    <- c(0.5, 1, 2)


# Coverage classes used to describe how StrainGR metrics depend on coverage
COV_BREAKS <- c(0, 0.2, 0.5, 1, 2, 5, Inf)
COV_LABELS <- c("<0.2x", "0.2-0.5x", "0.5-1x", "1-2x", "2-5x", ">=5x")

# Share of the E. coli population (strain abundance / all strains in the sample)
SHARE_BREAKS <- c(0, 0.1, 0.5, 1.0001)
SHARE_LABELS <- c("<10%", "10-50%", ">=50%")


# ── 4 │ Colours (validated for colour-vision deficiency, light background) ────
COL_ARM  <- c(Placebo = "#257de0", Azithromycin = "#f47230")
COL_FATE <- c("Retained, dominant"            = "#1757ac",
              "Retained, minor"               = "#84b9f3",
              "Not detected, adequate depth"  = "#ec4647",
              "Not detected, low depth"       = "#9e9e9e")   # grey = uninformative
COL_NSTRAIN <- c("No sample" = "#ffffff", "No E. coli strain" = "#d9d9d9",
                 "1 strain" = "#84b9f3", "2 strains" = "#2370cd", "3+ strains" = "#0e3d7e",
                 "StrainGR incomplete" = "#f2a600")
COL_REPL <- c("Pre-existing minor strain" = "#6a4ce2",
              "Newly detected reference"  = "#ec4647",
              "No E. coli strain"         = "#f2a600")


# ── 5 │ Helpers ────────────────────────────────────────────────────────────────
# Run 13708: StrainGE wrote "13708-DS-01", the metadata "13708-DS-0001"
fix_id      <- function(x) sub("-DS-(\\d\\d)$", "-DS-00\\1", x)
straingr_id <- function(x) sub("^13708-DS-00(\\d\\d)$", "13708-DS-\\1", x)   # back to the StrainGE file name

cov_class   <- function(x) cut(x, COV_BREAKS, COV_LABELS, right = FALSE)
share_class <- function(x) cut(x, SHARE_BREAKS, SHARE_LABELS, right = FALSE)

# State of a reference in a sample where it was NOT detected: is the non-detection informative?
# expected_cov = the strain's share x the sample's E. coli coverage (if it had stayed at that share)
absence_state <- function(expected_cov, dl = DL_PRIMARY)
  fifelse(expected_cov >= dl, "Not detected, adequate depth", "Not detected, low depth")

# Factor levels for time point, interval and arm (after reading a CSV back)
set_levels <- function(dt) {
  if ("TP" %in% names(dt))       dt[, TP := factor(TP, TP_LEVELS)]
  if ("arm" %in% names(dt))      dt[, arm := factor(arm, ARM_LEVELS)]
  if ("interval" %in% names(dt)) dt[, interval := factor(interval, INTERVALS$interval)]
  dt[]
}

# Write / read a table in Tables/
save_table <- function(dt, name) fwrite(dt, file.path(OUT$tables, paste0(name, ".csv")))
read_table <- function(name) set_levels(fread(file.path(OUT$tables, paste0(name, ".csv"))))

# Save a figure as PDF (vector) and PNG (600 dpi); width/height in mm
save_figure <- function(plot, name, width = 180, height = 120) {
  ggsave(file.path(OUT$plots, paste0(name, ".pdf")), plot, width = width, height = height,
         units = "mm", device = cairo_pdf)
  ggsave(file.path(OUT$plots, paste0(name, ".png")), plot, width = width, height = height,
         units = "mm", dpi = 600, device = ragg::agg_png, bg = "white")
  invisible(name)
}

# Publication theme: small sans text, light grid, no box
theme_pub <- function(base_size = 8) {
  theme_minimal(base_size = base_size, base_family = "sans") +
    theme(panel.grid.minor   = element_blank(),
          panel.grid.major   = element_line(colour = "#e7e7e7", linewidth = 0.25),
          axis.line          = element_line(colour = "#c2c2c2", linewidth = 0.3),
          axis.ticks         = element_line(colour = "#c2c2c2", linewidth = 0.3),
          axis.text          = element_text(colour = "#666666"),
          axis.title         = element_text(colour = "#191919"),
          strip.text         = element_text(face = "bold", colour = "#191919", hjust = 0),
          legend.position    = "bottom",
          legend.title       = element_text(colour = "#191919"),
          legend.key.size    = unit(3, "mm"),
          plot.title         = element_text(face = "bold", size = base_size + 1),
          plot.caption       = element_text(size = rel(0.85), colour = "#4d4d4d", hjust = 0),
          plot.tag           = element_text(face = "bold", size = base_size + 2))
}

# Shares within a vector (strain abundance -> share of the E. coli population)
share_of <- function(x) x / sum(x)

# Exact binomial 95% CI as two columns (for proportions in figures/tables)
binom_ci <- function(x, n) {
  ci <- mapply(function(a, b) if (b > 0) binom.test(a, b)$conf.int else c(NA, NA), x, n)
  list(lo = ci[1, ], hi = ci[2, ])
}

dir.create(OUT$diag, recursive = TRUE, showWarnings = FALSE)
