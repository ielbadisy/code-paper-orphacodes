## Rebuild every table and figure of the paper from the cached releases and
## the raw downloads in data/ (see data/SOURCES.md). Run from the project
## root: Rscript R/00-run-all.R. Each script writes its log to results/.

root <- normalizePath(Sys.getenv("PAPER_ROOT", "."))
Sys.setenv(PAPER_ROOT = root)
scripts <- c("01-churn", "02-designations", "02b-fuzzy-review", "03-icd",
             "04-registry", "05-checks")
logs <- c("01-churn" = "study1", "02-designations" = "study2", "02b-fuzzy-review" = "study2b",
          "03-icd" = "study3", "04-registry" = "study4", "05-checks" = "checks")
cat("orphacodes", as.character(packageVersion("orphacodes")), "\n")
for (s in scripts) {
  log <- file.path(root, "results", paste0(logs[[s]], ".log"))
  t0 <- Sys.time()
  rc <- system2(file.path(R.home("bin"), "Rscript"), file.path(root, "R", paste0(s, ".R")),
                stdout = log, stderr = log)
  cat(sprintf("%-18s %s  %5.1f min\n", s, if (rc == 0) "ok    " else "FAILED",
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  if (rc != 0) stop(s, " failed; see ", log)
}
writeLines(capture.output(sessionInfo()), file.path(root, "results", "sessioninfo.txt"))
