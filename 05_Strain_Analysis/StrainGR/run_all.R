#title:  run_all.R | run the whole analysis, scripts 00 to 05 in order
#use:    from the 1.TRAIL_02 folder:   Rscript R/run_all.R
#        (in RStudio: set the working directory to 1.TRAIL_02, then source this file)
#
# Each script reads its inputs from Tables/ and starts from the same random seed
# (set in _setup.R), so running a single script on its own gives the same result.

scripts <- c("00_data_import_QC.R",
             "01_strain_characterization.R",
             "02_pairwise_genomic_similarity.R",
             "03_strain_persistence_replacement.R",
             "04_longitudinal_statistics.R",
             "05_publication_plots.R")

for (s in scripts) {
  cat("\n==== ", s, " ====\n")
  t0 <- Sys.time()
  source(file.path("R", s), local = new.env())        # fresh environment for every script
  cat(sprintf("---- %s finished in %.0f s\n", s, as.numeric(difftime(Sys.time(), t0, units = "secs"))))
}
