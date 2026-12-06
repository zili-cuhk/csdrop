## rerun_status.R -- completeness of the full rerun (called by lsf/rerun.sh status and resubmit).
## For every array of lsf/rerun/arrays.txt in the chosen group, it lists the files that each
## task writes (with the same task maps as the R and MATLAB drivers), counts the tasks whose
## files all exist, and writes the missing LSF indices to logs/rerun_missing.txt as lines
## "name|indices" (for example "propAB|3,17,45-48").
## Usage: Rscript R/rerun_status.R [core|all] [--quiet]

source("R/dgp.R")                                     # task_map()
args <- commandArgs(trailingOnly = TRUE)
group <- if (length(args) >= 1 && !startsWith(args[1], "--")) args[1] else "core"
quiet <- "--quiet" %in% args

A <- read.table("lsf/rerun/arrays.txt", sep = "|", header = TRUE, quote = "",
                comment.char = "", colClasses = "character", na.strings = character(0))
if (group != "all") A <- A[A$group == group, , drop = FALSE]
if (nrow(A) == 0) stop("no arrays in group ", group)
S <- read.csv("scenarios.csv", stringsAsFactors = FALSE)
plan <- read.csv("fit_plan.csv", colClasses = "character", na.strings = character(0))

## MATLAB fits of fit_plan.csv run for one cell, with the rules of run_prop_fits.m
fits_for <- function(sc, fits) {
  P <- plan[plan$exp == sc$exp & plan$engine == "matlab", , drop = FALSE]
  if (sc$delta != 0) P <- P[P$skip_if_delta == "0", , drop = FALSE]
  if (fits != "all") P <- P[P$fit_id %in% strsplit(fits, ",")[[1]], , drop = FALSE]
  P <- P[P$only_if == "" | P$only_if == sc$baseline, , drop = FALSE]
  P$fit_id
}

## files written by task 'task' (global index, offset included) of array 'a'
outputs <- function(a, task) {
  k <- a$kind
  if (k == "calcheck") return(file.path("results", "calcheck", "calcheck.csv"))
  if (k == "expD") {                                 # run_expD_fits.m: n = 600, chunks of 20
    ns <- 600; ch <- 20; cs <- cumsum(ceiling(200 / ch))
    s <- which(task <= cs)[1]
    from <- (task - c(0, cs)[s] - 1) * ch[s] + 1
    pre <- if (a$outdir == "expDm") "Dm" else "D"
    return(file.path("results", a$outdir, sprintf("expD_%s%d_%04d.csv", pre, ns[s], from)))
  }
  cells <- S[eval(parse(text = a$cells), S), , drop = FALSE]
  if (k == "expF") {                                 # run_expF_fits.m: one replication per task
    s <- ceiling(task / 200); rep <- task - (s - 1) * 200
    return(file.path("results", a$outdir, sprintf("%s_%s_%04d.csv", a$outdir, cells$sid[s], rep)))
  }
  tm <- task_map(task, cells, as.integer(a$chunk))
  sc <- cells[tm$s, ]
  switch(k,
    gen   = file.path("data", sc$sid, sprintf("rep_%04d.csv", tm$from:tm$to)),
    comp  = file.path("results", "comp", sprintf("sel_%s_%s_%04d.csv",
                                                strsplit(a$fits, ",")[[1]], sc$sid, tm$from)),
    prop  = file.path("results", a$outdir, sprintf("sel_%s_%s_%04d.csv",
                                                  fits_for(sc, a$fits), sc$sid, tm$from)),
    liu   = file.path("results", "liu", sprintf("liu_%s_%04d.csv", sc$sid, tm$from)),
    path  = file.path("results", a$outdir, sprintf("path_%s_%04d.csv", sc$sid, tm$from)),
    pathB = file.path("results", "pathB", sprintf("pathB_%s_%04d.csv", sc$sid, tm$from)),
    stop("unknown kind ", k))
}

ranges <- function(x) {
  if (length(x) == 0) return("")
  b <- cumsum(c(1, diff(x) != 1))
  paste(tapply(x, b, function(v) if (length(v) == 1) v else paste0(v[1], "-", v[length(v)])),
        collapse = ",")
}

dir.create("logs", showWarnings = FALSE)
res <- data.frame(array = A$name, phase = A$phase, tasks = as.integer(A$tasks),
                  done = NA_integer_, missing = NA_integer_, files = NA_integer_,
                  stringsAsFactors = FALSE)
miss_lines <- character(0)
for (i in seq_len(nrow(A))) {
  a <- A[i, ]
  n <- as.integer(a$tasks); off <- as.integer(a$offset)
  f <- lapply(seq_len(n), function(t) outputs(a, t + off))
  ok <- vapply(f, function(x) length(x) > 0 && all(file.exists(x)) && all(file.size(x) > 0),
               logical(1))
  res$done[i] <- sum(ok); res$missing[i] <- sum(!ok); res$files[i] <- sum(lengths(f))
  if (any(!ok)) miss_lines <- c(miss_lines, paste0(a$name, "|", ranges(which(!ok))))
}
writeLines(miss_lines, file.path("logs", "rerun_missing.txt"))

if (!quiet) {
  cat(sprintf("%-10s %5s %6s %6s %8s %8s\n", "array", "phase", "tasks", "done", "missing", "files"))
  for (i in seq_len(nrow(res)))
    cat(sprintf("%-10s %5s %6d %6d %8d %8d\n", res$array[i], res$phase[i], res$tasks[i],
                res$done[i], res$missing[i], res$files[i]))
  cat(sprintf("\n%s: %d of %d tasks complete", group, sum(res$done), sum(res$tasks)))
  if (length(miss_lines)) {
    cat(", missing tasks (LSF indices):\n")
    cat(paste0("  ", sub("\\|", ": ", miss_lines)), sep = "\n")
  } else cat("\n")
}
