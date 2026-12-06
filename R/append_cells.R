## append_cells.R -- append the cells that were added to build_scenarios() after
## scenarios.csv was written, and their rows of fit_plan.csv, without changing any
## existing row. Running it again changes nothing.
## Usage: Rscript R/append_cells.R
## A new cell whose calibration settings match an existing cell reuses its dropout
## multiplier and administrative time. Otherwise the cell is calibrated here with
## calibrate_cell() of R/calibrate.R (a few seconds per cell).

source("R/dgp.R")
source("R/scenarios.R")
## the function definitions of R/calibrate.R (calibrate_cell, check_rates), without
## running its main block
for (e in parse("R/calibrate.R")) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) && is.call(e[[3]]) &&
      identical(e[[3]][[1]], as.name("function"))) eval(e, globalenv())
}
report_cell <- function(row) {
  r <- check_rates(row)
  cat(sprintf("%s %-8s %-7s tau=%.1f delta=%.1f f2=%.2f %s %s  mC=%.4f a=%.3f | rates e1 e2 C A %s\n",
              row$sid, row$signal, row$family, row$tau, row$delta, row$f2, row$baseline, row$admin,
              row$mC, row$a, paste(sprintf("%.4f", r), collapse = " ")))
}

## scenarios.csv
old <- read.csv("scenarios.csv", stringsAsFactors = FALSE)
new <- build_scenarios()
k <- seq_len(nrow(old))
if (nrow(new) < nrow(old) || !identical(new$sid[k], old$sid) ||
    !isTRUE(all(new$base_seed[k] == old$base_seed)))
  stop("scenarios.csv does not match the leading rows of build_scenarios()")
add <- new[-k, , drop = FALSE]
if (nrow(add) == 0) {
  cat("scenarios.csv is up to date\n")
} else {
  ## a new cell without calibration takes the dropout multiplier and administrative
  ## time of an existing cell with the same calibration settings (these do not
  ## depend on n or p); otherwise it is calibrated
  ck <- c("signal", "family", "tau", "delta", "f2", "baseline", "admin", "target_C", "target_A")
  key <- function(d) do.call(paste, c(lapply(d[ck], as.character), sep = "|"))
  cal <- old[!is.na(old$mC) & !is.na(old$a), ]
  for (i in which(is.na(add$mC) | is.na(add$a))) {
    j <- match(key(add[i, ]), key(cal))
    if (!is.na(j)) {
      add$mC[i] <- cal$mC[j]; add$a[i] <- cal$a[j]
      cat(add$sid[i], "uses the calibration of", cal$sid[j], "\n")
    } else {
      cc <- calibrate_cell(add$signal[i], add$family[i], add$tau[i], add$delta[i],
                           target_C = add$target_C[i], target_A = add$target_A[i],
                           f2 = add$f2[i], baseline = add$baseline[i], admin = add$admin[i])
      add$mC[i] <- cc[["mC"]]; add$a[i] <- cc[["a"]]
      report_cell(add[i, ])
    }
  }
  write.csv(rbind(old, add[, names(old)]), "scenarios.csv", row.names = FALSE)
  cat("scenarios.csv: appended", nrow(add), "cells:", paste(add$sid, collapse = " "), "\n")
}

## fit_plan.csv: the fits of the cells that violate J indep C | (T, Z) at tau0 = 0.5 (V)
plan_new <- c("V,PROP_TRUE,matlab,frank,true,0,gselo,0,0.05,auto,",
              "V,PROP_T00,matlab,frank,0,0,gselo,0,0.05,auto,",
              "V,LIU2026,matlab,frank,true,0,liu2026,0,0.05,auto,",
              "V,CS_LASSO,R,NA,NA,0,lasso,0,NA,auto,")
cur <- readLines("fit_plan.csv")
key <- function(x) sub("^([^,]*,[^,]*),.*$", "\\1", x)     # exp,fit_id
plan_add <- plan_new[!key(plan_new) %in% key(cur)]
if (length(plan_add) == 0) {
  cat("fit_plan.csv is up to date\n")
} else {
  writeLines(c(cur, plan_add), "fit_plan.csv")
  cat("fit_plan.csv: appended", length(plan_add), "rows\n")
}
