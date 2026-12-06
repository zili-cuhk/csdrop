## rerun_smoke_check.R -- last step of the smoke tests (lsf/rerun/smoke*.lsf), run inside the
## scratch copy. Compares every dataset and result file written there with replication 1
## of the earlier run in OLD (without the timing column 'seconds') and reports
## identical, differs, or new (no earlier file), with the largest time per replication.
## Usage: Rscript R/rerun_smoke_check.R OLD

args <- commandArgs(trailingOnly = TRUE)
old <- if (length(args) >= 1) args[1] else file.path(Sys.getenv("HOME"), "csdrop_v22")
cat("\n==== SMOKE CHECK (earlier run:", old, if (dir.exists(old)) "" else "not found", ")\n")

rd <- function(f) read.csv(f, colClasses = "character", na.strings = character(0),
                           check.names = FALSE)
tally <- c(identical = 0, differs = 0, new = 0)
say <- function(what, f, extra = "") {
  tally[[what]] <<- tally[[what]] + 1
  cat(sprintf("SMOKE %-9s %-46s %s\n", toupper(what), f, extra))
}

## datasets: byte-identical files
for (f in Sys.glob("data/*/rep_0001.csv")) {
  g <- file.path(old, f)
  if (!file.exists(g)) say("new", f) else
    if (unname(tools::md5sum(f)) == unname(tools::md5sum(g))) say("identical", f) else
      say("differs", f, "(dataset)")
}

## results: replication 1, every column except 'seconds'
for (f in list.files("results", pattern = "\\.csv$", recursive = TRUE, full.names = TRUE)) {
  N <- rd(f)
  secs <- if ("seconds" %in% names(N)) sprintf("max %.1f s", max(as.numeric(N$seconds), na.rm = TRUE)) else ""
  sub <- basename(dirname(f))
  pat <- if (sub %in% c("expF", "expG", "expH")) basename(f) else
    sub("_[0-9]{4}\\.csv$", "_*.csv", basename(f))
  G <- Sys.glob(file.path(old, "results", sub, pat))
  if (length(G) == 0) { say("new", f, secs); next }
  O <- do.call(rbind, lapply(G, rd))
  if ("rep" %in% names(N)) { N <- N[N$rep == "1", , drop = FALSE]; O <- O[O$rep == "1", , drop = FALSE] }
  N$seconds <- NULL; O$seconds <- NULL
  if (!identical(names(N), names(O)) || nrow(N) != nrow(O)) {
    say("differs", f, sprintf("(%d rows and %d columns now, %d and %d before) %s",
                              nrow(N), ncol(N), nrow(O), ncol(O), secs))
    next
  }
  N <- N[do.call(order, unname(as.list(N))), , drop = FALSE]
  O <- O[do.call(order, unname(as.list(O))), , drop = FALSE]
  nd <- sum(as.matrix(N) != as.matrix(O))
  if (nd == 0) say("identical", f, secs) else
    say("differs", f, sprintf("(%d of %d values) %s", nd, length(as.matrix(N)), secs))
}
cat(sprintf("SMOKE SUMMARY  %d identical to the earlier run, %d differ, %d new\n",
            tally[["identical"]], tally[["differs"]], tally[["new"]]))
