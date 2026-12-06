## rerun_calcheck.R -- recompute the calibration constants of the simulation design and
## compare them with scenarios.csv, which is not changed. For every distinct setting
## (signal, copula family, tau0, delta, f2, baseline, administrative censoring, and the
## target dropout and administrative proportions) the dropout multiplier mC and the
## administrative time a are recomputed with calibrate_cell() of R/calibrate.R, and the
## censoring proportions are checked on a second sample with check_rates().
## Usage: Rscript R/rerun_calcheck.R [n]     (n = 200000 as in the paper)
## Output: results/calcheck/calcheck.csv

source("R/dgp.R")
source("R/scenarios.R")
## the function definitions of R/calibrate.R, without running its main block
for (e in parse("R/calibrate.R")) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) &&
      identical(e[[3]][[1]], as.name("function"))) eval(e, globalenv())
}
args <- commandArgs(trailingOnly = TRUE)
ncal <- if (length(args) >= 1) as.numeric(args[1]) else 2e5

S <- read_scenarios()
ck <- c("signal", "family", "tau", "delta", "f2", "baseline", "admin", "target_C", "target_A")
key <- do.call(paste, c(lapply(S[ck], as.character), sep = "|"))
first <- which(!duplicated(key))
out <- vector("list", length(first))
for (j in seq_along(first)) {
  i <- first[j]
  t0 <- proc.time()[["elapsed"]]
  cc <- calibrate_cell(S$signal[i], S$family[i], S$tau[i], S$delta[i], n = ncal,
                       target_C = S$target_C[i], target_A = S$target_A[i],
                       f2 = S$f2[i], baseline = S$baseline[i], admin = S$admin[i])
  row <- S[i, ]; row$mC <- cc[["mC"]]; row$a <- cc[["a"]]
  r <- check_rates(S[i, ])                           # proportions under the stored constants
  same <- S[key == key[i], ]
  frozen <- any(FROZEN$signal == S$signal[i] & FROZEN$tau == S$tau[i] & FROZEN$mC == S$mC[i])
  out[[j]] <- data.frame(
    setting = key[i], cells = paste(same$sid, collapse = " "), frozen = frozen,
    mC_stored = S$mC[i], mC_recomputed = cc[["mC"]],
    a_stored = S$a[i], a_recomputed = cc[["a"]],
    rel_diff_mC = abs(cc[["mC"]] / S$mC[i] - 1), rel_diff_a = abs(cc[["a"]] / S$a[i] - 1),
    stored_consistent = all(same$mC == S$mC[i] & same$a == S$a[i]),
    event1 = r[["event1"]], event2 = r[["event2"]], dropout = r[["dropout"]], admin = r[["admin"]],
    seconds = proc.time()[["elapsed"]] - t0, stringsAsFactors = FALSE)
  cat(sprintf("%-50s %s mC %.6f vs %.6f  a %.5f vs %.5f  proportions %s  (%s)\n", key[i],
              if (frozen) "F" else " ", cc[["mC"]], S$mC[i], cc[["a"]], S$a[i],
              paste(sprintf("%.3f", r), collapse = " "), same$sid[1]))
}
res <- do.call(rbind, out)
dir.create(file.path("results", "calcheck"), recursive = TRUE, showWarnings = FALSE)
write.csv(res, file.path("results", "calcheck", "calcheck.csv"), row.names = FALSE)
cat(sprintf("\n%d settings, %d cells. %s\n", nrow(res), nrow(S),
            if (all(res$stored_consistent)) "Cells with the same setting share their constants."
            else "Some cells with the same setting have different stored constants."))
cat(sprintf("Largest relative difference from the stored constants: mC %.1e, a %.1e (calibrated by R/calibrate.R)\n",
            max(res$rel_diff_mC[!res$frozen]), max(res$rel_diff_a[!res$frozen])))
cat(sprintf("and mC %.1e, a %.1e for the settings marked F, whose constants are FROZEN in R/dgp.R from\n",
            max(res$rel_diff_mC[res$frozen]), max(res$rel_diff_a[res$frozen])))
cat("an earlier calibration. The proportions of event 1, event 2, dropout, and administrative\n")
cat("censoring are computed under the stored constants on a second sample of 10^6 observations.\n")
