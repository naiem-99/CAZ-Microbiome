#title:  00_data_import_QC.R | import, harmonise and quality-check all inputs
#input:  the files listed in _setup.R (read only)
#output: Tables/00_*.csv  (inventory, QC checks, processed sample/strain/participant tables)
#        Reports/00_QC_log.txt (key numbers of this run)
#
# Sections
#   1. Setup
#   2. File inventory (and search for StrainGR compare / HDF5 / track files)
#   3. Load the inputs
#   4. Sample identifiers
#   5. StrainGR column checks
#   6. StrainGST calls vs StrainGR references
#   7. Species table: sequencing depth, E. coli reads, Shannon diversity
#   8. Sample table (one row per stool sample)
#   9. Strain table (one row per strain call)
#  10. Analysis parameters (detection limit, E. coli coverage calibration)
#  11. Participant and design summaries
#  12. Save


# ── 1 │ Setup ──────────────────────────────────────────────────────────────────
source("R/_setup.R")
qc_log <- character()                       # key numbers, written to Reports/ at the end
note   <- function(...) qc_log <<- c(qc_log, sprintf(...))


# ── 2 │ File inventory ─────────────────────────────────────────────────────────
inventory <- data.table(role = names(IN), path = unlist(IN))
inventory[, `:=`(exists = file.exists(path), size_MB = round(file.size(path) / 1e6, 2))]
stopifnot("An input file is missing" = all(inventory$exists))

# StrainGR outputs that are NOT summary tables: compare tables, HDF5 call files, tracks
found <- list.files(file.path(STRAIN, c("1.StrainGE_output", "2.Strain_GR", "CAZ_StrainGE_Ecoli_trial_pipeline")),
                    recursive = TRUE, full.names = TRUE, ignore.case = TRUE,
                    pattern = "\\.(hdf5|h5|bed|bedgraph|vcf)(\\.gz)?$|compare.*\\.tsv$|details.*\\.tsv$")
found <- grep("1\\.TRAIL_", found, value = TRUE, invert = TRUE)      # skip analysis folders
note("StrainGR compare / HDF5 / BED / VCF files found: %d", length(found))


# ── 3 │ Load the inputs ────────────────────────────────────────────────────────
gr     <- fread(IN$gr_master)        # StrainGR call summary: one row per sample x reference
gr_sum <- fread(IN$gr_summary)       # StrainGR per-sample summary (derived from gr)
gr_rf  <- fread(IN$gr_ref_freq)      # StrainGR reference frequency (derived from gr)
gr_inc <- fread(IN$gr_incomplete)    # samples whose StrainGR run did not finish
gst    <- fread(IN$gst_calls)        # StrainGST strain calls
det    <- fread(IN$gst_detection)    # StrainGST: every sample run, with or without a strain
refs   <- fread(IN$ref_names)        # NCBI names of the reference genomes
meta   <- fread(IN$metadata)         # study metadata: one row per stool sample
species_raw <- fread(IN$species, colClasses = "character")   # Kraken species counts

loaded <- list(gr_master = gr, gr_summary = gr_sum, gr_ref_freq = gr_rf, gr_incomplete = gr_inc,
               gst_calls = gst, gst_detection = det, ref_names = refs, species = species_raw, metadata = meta)
inventory[, `:=`(rows = sapply(loaded[role], nrow), cols = sapply(loaded[role], ncol))]
inventory <- rbind(inventory, data.table(
  role = "straingr_compare_hdf5_tracks", path = paste(found, collapse = "; "), exists = length(found) > 0,
  size_MB = NA, rows = length(found), cols = NA), fill = TRUE)


# ── 4 │ Sample identifiers ─────────────────────────────────────────────────────
gr[,     sample_id := fix_id(sample_id)]
gr_sum[, sample_id := fix_id(sample_id)]
gr_inc[, sample_id := fix_id(sample_id)]
gst[,    sample_id := fix_id(sample_id)]
det[,    sample_id := fix_id(sample_id)]

id_checks <- data.table(
  check = c("metadata SampleID duplicated", "metadata CAZ_HH x TP duplicated",
            "CAZ_HH to PID is one-to-one", "StrainGR samples not in metadata",
            "metadata samples without StrainGST result", "StrainGST samples not in metadata"),
  value = c(sum(duplicated(meta$SampleID)), sum(duplicated(meta[, .(CAZ_HH, TP)])),
            uniqueN(meta[, .(CAZ_HH, PID)]) == uniqueN(meta$CAZ_HH),
            length(setdiff(gr$sample_id, meta$SampleID)),
            length(setdiff(meta$SampleID, det$sample_id)),
            length(setdiff(det$sample_id, meta$SampleID))))
stopifnot("StrainGR samples without metadata" = id_checks[4, value] == 0,
          "Metadata samples without StrainGST" = id_checks[5, value] == 0)
note("StrainGST samples not in metadata (controls/unlinked, excluded): %s",
     paste(setdiff(det$sample_id, meta$SampleID), collapse = ", "))


# ── 5 │ StrainGR column checks ─────────────────────────────────────────────────
gr_columns <- data.table(column = names(gr), class = sapply(gr, class), n_missing = colSums(is.na(gr)))
num_stats  <- rbindlist(lapply(names(gr)[sapply(gr, is.numeric)], function(v)
  data.table(column = v, min = min(gr[[v]]), median = median(gr[[v]]), max = max(gr[[v]]))))
gr_columns <- merge(gr_columns, num_stats, by = "column", all.x = TRUE, sort = FALSE)

# Which denominator does each percentage use? (max |reported - recomputed|; ~0.0005 = rounding)
pct_checks <- data.table(
  column  = c("callablePct", "confirmedPct", "snpPct", "multiPct", "lowmqPct", "highPct"),
  formula = c("callable/length", "confirmed/callable", "snps/(callable - multi)",
              "multi/callable", "lowmq/length", "high/length"),
  max_abs_difference = gr[, c(max(abs(callablePct  - 100 * callable / length)),
                              max(abs(confirmedPct - 100 * confirmed / callable)),
                              max(abs(snpPct       - 100 * snps / (callable - multi))),
                              max(abs(multiPct     - 100 * multi / callable)),
                              max(abs(lowmqPct     - 100 * lowmq / length)),
                              max(abs(highPct      - 100 * high / length)))])
stopifnot("A percentage column does not match its formula" = all(pct_checks$max_abs_difference < 0.001))

gr_checks <- data.table(
  check = c("duplicated sample x reference rows", "rows per sample = n_reference_predictions",
            "reference frequency table = counts in master", "incomplete samples present in master"),
  ok = c(sum(duplicated(gr[, .(sample_id, ref)])) == 0,
         all(merge(gr[, .N, by = sample_id], gr_sum, by = "sample_id")[, N == n_reference_predictions]),
         all(merge(gr[, .N, by = ref], gr_rf, by = "ref")[, N == n_samples]),
         !any(gr_inc$sample_id %in% gr$sample_id)))
stopifnot(all(gr_checks$ok))


# ── 6 │ StrainGST calls vs StrainGR references ─────────────────────────────────
# StrainGR uses one concatenated reference built by 'straingr prepare-ref', which
# drops references too similar to another selected one. A StrainGST call can therefore
# be absent from the StrainGR table of the same sample.
ref_sets <- merge(gst[, .(gst_refs = list(sort(unique(strain)))), by = sample_id],
                  gr[,  .(gr_refs  = list(sort(unique(ref)))),    by = sample_id], by = "sample_id")
ref_sets[, `:=`(n_gst = lengths(gst_refs), n_gr = lengths(gr_refs),
                dropped = mapply(setdiff, gst_refs, gr_refs, SIMPLIFY = FALSE),
                added   = mapply(setdiff, gr_refs, gst_refs, SIMPLIFY = FALSE))]
ref_sets[, relation := fcase(lengths(dropped) == 0 & lengths(added) == 0, "identical",
                             lengths(added) == 0, "StrainGR subset of StrainGST", default = "other")]
dropped_refs <- unique(unlist(ref_sets$dropped))
note("StrainGST vs StrainGR reference sets: %s",
     paste(names(table(ref_sets$relation)), table(ref_sets$relation), sep = " = ", collapse = "; "))
note("References called by StrainGST but never present in any StrainGR table: %d of %d dropped",
     sum(!dropped_refs %in% gr$ref), length(dropped_refs))
ref_set_table <- ref_sets[relation != "identical",
                          .(sample_id, n_gst, n_gr, dropped = sapply(dropped, paste, collapse = ";"))]


# ── 7 │ Species table: depth, E. coli reads, Shannon ───────────────────────────
species_cols <- (which(names(species_raw) == "Age_Group") + 1):ncol(species_raw)   # species follow the metadata
counts <- as.matrix(species_raw[, ..species_cols])
counts <- suppressWarnings(matrix(as.numeric(trimws(counts)), nrow = nrow(counts),
                                  dimnames = list(species_raw$SampleID, colnames(counts))))
note("Species table: %d samples x %d species; %d non-numeric cells set to 0",
     nrow(counts), ncol(counts), sum(is.na(counts)))
counts[is.na(counts)] <- 0

depth <- rowSums(counts)                                     # reads classified to a species
prop  <- counts / depth
kraken <- data.table(sample_id   = rownames(counts),
                     depth       = depth,
                     ecoli_reads = counts[, "Escherichia coli"],
                     ecoli_pct   = 100 * counts[, "Escherichia coli"] / depth,
                     shannon     = -rowSums(prop * log(prop), na.rm = TRUE))
rm(counts, prop, species_raw); invisible(gc())


# ── 8 │ Sample table ───────────────────────────────────────────────────────────
samples <- meta[, .(sample_id = SampleID, participant = CAZ_HH, PID, TP = unname(TP_MAP[TP]),
                    day = unname(TP_DAY[TP_MAP[TP]]), arm = Treatmentcode, seq_run = SeqRun,
                    hh_type = Type, age_group = Age_Group, sex = Gender, comments = Comments)]
# Age and sex come from one household member; they describe the stool donor only when
# the household had a single enrolled contact (see 0.Meta-Data-Processing.R)
samples[, demographics_reliable := hh_type == "Unique"]

samples <- merge(samples, det[, .(sample_id, gst_n = n_strain_predictions, gst_detected = strain_detected)],
                 by = "sample_id", all.x = TRUE)
samples <- merge(samples, kraken, by = "sample_id", all.x = TRUE)
samples <- merge(samples, gr[, .(n_strains = .N, total_cov = sum(coverage), total_abund = sum(abundance)),
                             by = sample_id], by = "sample_id", all.x = TRUE)

samples[, status := fcase(sample_id %in% gr_inc$sample_id, "StrainGR incomplete",
                          gst_detected == 0,                "No E. coli strain",
                          !is.na(n_strains),                "Strain(s) detected")]
stopifnot("Sample without status" = !anyNA(samples$status))
samples[status == "No E. coli strain", n_strains := 0L]


# ── 9 │ Strain table ───────────────────────────────────────────────────────────
strains <- merge(gr, samples[, .(sample_id, participant, TP, day, arm, seq_run, total_cov)], by = "sample_id")
strains[, `:=`(share = share_of(abundance), rank = frank(-abundance, ties.method = "first")), by = sample_id]
strains[, dominant := rank == 1L]
strains <- merge(strains, refs[, .(ref = strain, strain_name, isolation_source, host, country)],
                 by = "ref", all.x = TRUE)
note("References without an NCBI name: %d", strains[is.na(strain_name), uniqueN(ref)])

dominant <- strains[dominant == TRUE, .(sample_id, dominant_ref = ref, dominant_share = share)]
samples  <- merge(samples, dominant, by = "sample_id", all.x = TRUE)


# ── 10 │ Analysis parameters ──────────────────────────────────────────────────
# (a) Lowest coverages at which StrainGR saw a strain: the basis of the detection limit
cov_q <- quantile(strains$coverage, c(0, 0.01, 0.025, 0.05, 0.10))

# (b) E. coli coverage for samples with no StrainGR result. StrainGR total coverage is
#     proportional to Kraken E. coli reads; the median ratio converts reads to coverage.
calib  <- samples[status == "Strain(s) detected" & ecoli_reads > 0]
k_cov  <- median(calib$total_cov / calib$ecoli_reads)
rho    <- cor(calib$total_cov, calib$ecoli_reads, method = "spearman")
samples[, `:=`(ecoli_cov = fifelse(status == "Strain(s) detected", total_cov, k_cov * ecoli_reads),
               ecoli_cov_source = fifelse(status == "Strain(s) detected", "StrainGR", "Kraken-calibrated"))]

params <- data.table(
  parameter = c(paste0("strain_coverage_q", c("0", "01", "025", "05", "10")),
                "DL_primary", "DL_sensitivity", "COV_SNP_primary", "COV_SNP_sensitivity",
                "kraken_reads_to_coverage_k", "spearman_total_cov_vs_ecoli_reads"),
  value = c(signif(cov_q, 3), DL_PRIMARY, paste(DL_SENS, collapse = ";"),
            COV_SNP_PRIMARY, paste(COV_SNP_SENS, collapse = ";"), signif(k_cov, 4), round(rho, 3)),
  note = c("min coverage of a detected strain", "1st percentile", "2.5th percentile",
           "5th percentile", "10th percentile",
           "a non-detection is informative if the expected coverage is >= this (x)",
           "sensitivity values (x)", "min coverage of both samples for SNP-summary comparisons (x)",
           "sensitivity values (x)", "coverage (x) per Kraken E. coli read; median of total_cov/ecoli_reads",
           "agreement between StrainGR coverage and Kraken E. coli reads"))


# ── 11 │ Participant and design summaries ──────────────────────────────────────
participants <- samples[, .(arm = arm[1], PID = PID[1], seq_run = seq_run[1], hh_type = hh_type[1],
                            age_group = age_group[1], sex = sex[1],
                            demographics_reliable = demographics_reliable[1],
                            n_samples = .N,
                            timepoints = paste(TP[order(day)], collapse = "+"),
                            n_with_strain = sum(status == "Strain(s) detected"),
                            strain_pattern = paste(fifelse(gst_detected[order(day)] == 1, "+", "-"), collapse = "")),
                        by = participant]

design_tp_arm <- samples[, .(samples = .N,
                             strain_detected = sum(gst_detected == 1),
                             pct_detected = round(100 * mean(gst_detected == 1), 1),
                             straingr_complete = sum(status == "Strain(s) detected"),
                             straingr_incomplete = sum(status == "StrainGR incomplete"),
                             median_strains_if_detected = as.numeric(median(n_strains[status == "Strain(s) detected"])),
                             median_depth_M = round(median(depth) / 1e6, 2),
                             median_ecoli_pct = round(median(ecoli_pct), 3)),
                         keyby = .(TP = factor(TP, TP_LEVELS), arm = factor(arm, ARM_LEVELS))]

design_participants <- participants[, .(participants = .N,
                                        all_three_timepoints = sum(n_samples == 3),
                                        strain_at_all_samples = sum(n_with_strain == n_samples),
                                        unique_household = sum(hh_type == "Unique")),
                                    keyby = .(arm = factor(arm, ARM_LEVELS))]

note("Samples: %d | participants: %d | timepoints: %s", nrow(samples), uniqueN(samples$participant),
     paste(names(table(samples$TP)), table(samples$TP), sep = "=", collapse = ", "))
note("Sample status: %s", paste(names(table(samples$status)), table(samples$status), sep = " = ", collapse = "; "))
note("Strain calls (StrainGR): %d in %d samples; %d references", nrow(strains), uniqueN(strains$sample_id), uniqueN(strains$ref))
note("Participants missing a timepoint: %s", paste(participants[n_samples < 3, participant], collapse = ", "))
note("Detection limit: coverage of detected strains min %.3f, 2.5%% %.3f, 5%% %.3f; primary DL = %.2fx",
     cov_q[1], cov_q[3], cov_q[4], DL_PRIMARY)
note("Kraken -> coverage calibration: k = %.3g x per read (Spearman rho = %.2f, n = %d)", k_cov, rho, nrow(calib))


# ── 12 │ Save ──────────────────────────────────────────────────────────────────
save_table(inventory,           "00_file_inventory")
save_table(id_checks,           "00_identifier_checks")
save_table(gr_columns,          "00_straingr_column_qc")
save_table(pct_checks,          "00_straingr_percentage_denominators")
save_table(gr_checks,           "00_straingr_consistency_checks")
save_table(ref_set_table,       "00_straingst_vs_straingr_reference_sets")
save_table(params,              "00_analysis_parameters")
save_table(design_tp_arm,       "00_design_by_timepoint_arm")
save_table(design_participants, "00_design_participants")
save_table(samples,             "00_samples")
save_table(strains[order(participant, day, rank)], "00_strains")
save_table(participants,        "00_participants")
writeLines(qc_log, file.path(OUT$reports, "00_QC_log.txt"))
cat(qc_log, sep = "\n")
