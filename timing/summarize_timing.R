## summarize_timing.R -- summary of the computing-time study, run in timing/work/ by run_timing.sh
##   Rscript ../summarize_timing.R ../cluster_reference.csv ../cluster_supports.csv
## Writes ../timing_summary.csv and prints the mean time per data set of each method,
## the cluster time on the same data sets, and the agreement of the selected supports.
args <- commandArgs(trailingOnly = TRUE)
ref_times <- if (length(args) >= 1) args[1] else "../cluster_reference.csv"
ref_sups <- if (length(args) >= 2) args[2] else "../cluster_supports.csv"

read_dir <- function(dir, pattern, classes) {
  f <- list.files(dir, pattern = pattern, full.names = TRUE)
  if (length(f) == 0) return(NULL)
  do.call(rbind, lapply(f, read.csv, stringsAsFactors = FALSE, colClasses = classes))
}
chr <- c(sid = "character", support = "character", status = "character")
P <- read_dir("results/prop", "^sel_.*[.]csv$", chr)   # CopCR, CR-GSELO, MPL
C <- read_dir("results/comp", "^sel_.*[.]csv$", chr)   # lasso comparators
L <- read_dir("results/liu", "^liu_.*[.]csv$", chr)    # Full and Oracle
G <- read_dir("results/path", "^path_.*[.]csv$", c(sid = "character", status = "character"))

## one time per (scenario, replicate, fit); the same value is repeated on every row
per_fit <- function(d, fitcol) {
  if (is.null(d) || nrow(d) == 0) return(NULL)
  key <- paste(d$sid, d$rep, d[[fitcol]], sep = "|")
  do.call(rbind, lapply(split(seq_len(nrow(d)), key), function(i) data.frame(
    sid = d$sid[i[1]], rep = d$rep[i[1]], fit = as.character(d[[fitcol]][i[1]]),
    seconds = d$seconds[i[1]], ok = all(d$status[i] %in% "ok"), stringsAsFactors = FALSE)))
}
tim <- rbind(per_fit(P, "fit_id"), per_fit(C, "fit_id"), per_fit(L, "fit"))
if (!is.null(G) && nrow(G) > 0) {
  g <- G[!duplicated(G[c("sid", "rep", "tau")]), ]
  gs <- aggregate(seconds ~ sid + rep, data = g, FUN = sum)   # total over the association grid
  okg <- tapply(G$status %in% "ok", paste(G$sid, G$rep), all)
  gs$fit <- "GRID"
  gs$ok <- as.vector(okg[paste(gs$sid, gs$rep)])
  tim <- rbind(tim, gs[c("sid", "rep", "fit", "seconds", "ok")])
}
if (is.null(tim) || nrow(tim) == 0) stop("no timing results found under results/")

lab <- c(PROP_T05 = "CopCR", GRID = "CopCR over the association grid", PROP_T00 = "CR-GSELO",
         LIU2026 = "MPL", FULL = "Full", ORACLE = "Oracle",
         CS_LASSO = "Cause-specific lasso", FG_LASSO = "Fine-Gray lasso")
tim <- tim[tim$fit %in% names(lab), ]
S <- do.call(rbind, lapply(split(tim, paste(tim$sid, tim$fit)), function(x) data.frame(
  sid = x$sid[1], fit = x$fit[1], reps = nrow(x), all_ok = all(x$ok),
  local_mean = mean(x$seconds), local_sd = if (nrow(x) > 1) sd(x$seconds) else NA_real_,
  stringsAsFactors = FALSE)))

S$cluster_mean <- NA_real_
if (file.exists(ref_times)) {
  ref <- read.csv(ref_times, stringsAsFactors = FALSE, colClasses = c(sid = "character"))
  ref <- merge(ref, unique(tim[c("sid", "rep")]), by = c("sid", "rep"))   # same data sets as here
  if (nrow(ref) > 0) {
    Rm <- aggregate(seconds ~ sid + fit, data = ref, FUN = mean)
    S$cluster_mean <- Rm$seconds[match(paste(S$sid, S$fit), paste(Rm$sid, Rm$fit))]
  }
}
S$p <- ifelse(S$sid == "A15", 10, ifelse(S$sid == "A21", 40, NA))
S <- S[order(S$p, match(S$fit, names(lab))), ]
out <- data.frame(p = S$p, method = unname(lab[S$fit]), reps = S$reps, all_ok = S$all_ok,
                  local_mean = round(S$local_mean, 2), local_sd = round(S$local_sd, 2),
                  cluster_mean = round(S$cluster_mean, 2),
                  ratio = round(S$local_mean / S$cluster_mean, 2), stringsAsFactors = FALSE)
write.csv(out, "../timing_summary.csv", row.names = FALSE)

if (file.exists("matlab_version.txt")) cat(readLines("matlab_version.txt"), sep = "\n")
cat(R.version.string, "\n\n")
cat("Seconds per data set (local = this computer, cluster = the same data sets on the cluster,\n",
    "ratio = local / cluster)\n\n", sep = "")
print(out, row.names = FALSE)

if (file.exists(ref_sups)) {
  keep <- c("sid", "rep", "fit_id", "margin", "support")
  loc <- rbind(
    if (!is.null(P)) P[P$criterion == "EBIC1.00" & P$status %in% "ok", keep],
    if (!is.null(C)) C[C$criterion == "bic" & C$status %in% "ok", keep])
  if (!is.null(loc) && nrow(loc) > 0) {
    RS <- read.csv(ref_sups, stringsAsFactors = FALSE,
                   colClasses = c(sid = "character", support = "character"))
    M <- merge(loc, RS, by = c("sid", "rep", "fit_id", "margin"), suffixes = c("", "_cluster"))
    M$support[is.na(M$support)] <- ""
    M$support_cluster[is.na(M$support_cluster)] <- ""
    M$same <- M$support == M$support_cluster
    A <- aggregate(same ~ fit_id, data = M,
                   FUN = function(x) sprintf("%d of %d", sum(x), length(x)))
    cat("\nSelected supports equal to the cluster ones (EBIC_1 for MATLAB fits, BIC for the lasso):\n")
    print(A, row.names = FALSE)
  }
}
