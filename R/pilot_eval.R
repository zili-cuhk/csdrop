## pilot_eval.R -- compares tuning rules of Algorithm 1 on the pilot replications written by
## matlab/run_tuning_pilot.m (results/pilot/pilot_*.csv). A rule selects one retained
## candidate (gamma_P, theta) per replication and fit by
##   grid     default (gamma_P <= 0.125) or extended (gamma_P <= 0.5)
##   starts   2 (current) or 4 starts per penalized fit
##   gamma_E  EBIC coefficient 0 (BIC), 0.25, 0.5, 1, or cc = 1 - log n / {2 log(3p)}
##            (Chen and Chen, 2008)
##   delta    0 (minimum EBIC) or 2 (smallest support within 2 of the minimum EBIC)
## The current algorithm is grid default, 2 starts, gamma_E 0.25, delta 0. For every rule the
## output gives, by number of covariates and fit (CopCR at the true tau, CR-GSELO at tau = 0),
## the proportions of replications with correct event, dropout and joint supports and the
## average numbers of false positives and false negatives over the three margins.
## Usage: Rscript R/pilot_eval.R      Output: results/pilot/pilot_summary.csv

truth <- list(c(1, 2, 5), c(1, 3, 6), c(2, 4, 7))
f <- list.files(file.path("results", "pilot"), pattern = "^pilot_.*_[0-9]{4}\\.csv$", full.names = TRUE)
if (length(f) == 0) stop("no pilot results in results/pilot")
cc <- c(sid = "character", fit = "character", src = "character", s1 = "character",
        s2 = "character", s3 = "character", status = "character")
D <- do.call(rbind, lapply(f, read.csv, colClasses = cc, na.strings = "NaN"))
cat(sprintf("%d files, %d candidate rows, %d failed fits\n", length(f), nrow(D), sum(D$status != "ok")))
D <- D[D$status == "ok", ]
for (k in c("s1", "s2", "s3")) D[[k]][is.na(D[[k]])] <- ""

lch <- function(P, q) lgamma(P + 1) - lgamma(q + 1) - lgamma(P - q + 1)
sets <- function(x) if (x == "") integer(0) else as.integer(strsplit(x, ";")[[1]])
score <- function(r) {
  s <- list(sets(r$s1), sets(r$s2), sets(r$s3))
  ok <- mapply(setequal, s, truth)
  c(event = ok[1] && ok[2], dropout = ok[3], joint = all(ok),
    FP = sum(mapply(function(a, b) length(setdiff(a, b)), s, truth)),
    FN = sum(mapply(function(a, b) length(setdiff(b, a)), s, truth)))
}
pick <- function(d, g, gmax, delta) {
  d <- d[d$gP <= gmax + 1e-12, ]
  if (nrow(d) == 0) return(NULL)
  if (identical(g, "cc")) g <- max(0, 1 - log(d$n[1]) / (2 * log(3 * d$p[1])))
  e <- -2 * d$ell + (d$qR + 3 * d$M) * log(d$n) + 2 * g * lch(3 * d$p, d$qR)
  keep <- e <= min(e) + delta + 1e-10 * abs(min(e))
  d <- d[keep, ]; e <- e[keep]
  d[if (delta > 0) order(d$qR, e)[1] else order(e, d$qR, d$gP, d$theta)[1], ]
}

rules <- expand.grid(delta = c(0, 2), gamma = c("0", "0.25", "0.5", "1", "cc"),
                     starts = c(2, 4), grid = c("default", "extended"), stringsAsFactors = FALSE)
G <- split(D, list(D$sid, D$rep, D$fit, D$nstarts), drop = TRUE)
res <- list()
for (i in seq_len(nrow(rules))) {
  ru <- rules[i, ]
  g <- if (ru$gamma == "cc") "cc" else as.numeric(ru$gamma)
  gmax <- if (ru$grid == "default") 0.125 else 0.5
  for (d in G) {
    if (d$nstarts[1] != ru$starts) next
    r <- pick(d, g, gmax, ru$delta)
    if (is.null(r)) next
    res[[length(res) + 1]] <- data.frame(grid = ru$grid, starts = ru$starts, gamma = ru$gamma,
      delta = ru$delta, sid = r$sid, rep = r$rep, fit = r$fit, p = r$p, t(score(r)))
  }
}
R <- do.call(rbind, res)
A <- aggregate(cbind(event, dropout, joint, FP, FN) ~ grid + starts + gamma + delta + p + fit,
               data = R, FUN = mean)
A$reps <- aggregate(joint ~ grid + starts + gamma + delta + p + fit, data = R, FUN = length)$joint
write.csv(A, file.path("results", "pilot", "pilot_summary.csv"), row.names = FALSE)

## same supports with 4 starts as with 2 (current rule)?
cur <- R[R$grid == "default" & R$gamma == "0.25" & R$delta == 0, ]
two <- cur[cur$starts == 2, ]; four <- cur[cur$starts == 4, ]
m <- merge(two, four, by = c("sid", "rep", "fit"))
cat(sprintf("4 instead of 2 starts changes the joint correctness in %d of %d fits (current rule)\n",
            sum(m$joint.x != m$joint.y), nrow(m)))

show <- function(fit) {
  cat(sprintf("\n== %s: joint Pcorr (event Pcorr, FP, FN); rows are rules, columns p\n",
              if (fit == "cop") "CopCR (true tau)" else "CR-GSELO (tau = 0)"))
  B <- A[A$fit == fit, ]
  ps <- sort(unique(B$p))
  key <- unique(B[, c("grid", "starts", "gamma", "delta")])
  key <- key[order(key$grid, key$starts, match(key$gamma, c("0", "0.25", "0.5", "1", "cc")), key$delta), ]
  cat(sprintf("%-9s %6s %5s %5s", "grid", "starts", "gamma", "delta"),
      sprintf("   %-28s", paste0("p = ", ps)), "\n")
  for (i in seq_len(nrow(key))) {
    k <- key[i, ]
    cells <- sapply(ps, function(pp) {
      b <- B[B$grid == k$grid & B$starts == k$starts & B$gamma == k$gamma & B$delta == k$delta & B$p == pp, ]
      if (nrow(b) == 0) return(sprintf("%-28s", "-"))
      sprintf("%-28s", sprintf("%.3f (%.3f, %.2f, %.2f)", b$joint, b$event, b$FP, b$FN))
    })
    mark <- if (k$grid == "default" && k$starts == 2 && k$gamma == "0.25" && k$delta == 0) "  <- current" else ""
    cat(sprintf("%-9s %6d %5s %5g", k$grid, k$starts, k$gamma, k$delta), paste0("   ", cells), mark, "\n")
  }
}
show("cop")
show("ind")
