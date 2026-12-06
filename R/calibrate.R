## calibrate.R -- calibrate (mC, a) for the Exp B and Study 2 cells and write scenarios.csv.
## Targets: target_C dropout and target_A administrative censoring (20% and 15% by default).
## Values for Study 2 from calibrate_cell() below (seed 2026, n = 200000), for the
## moderate coefficients of December 2026:
##   S01 dropout 10%  mC=0.422 a=11.06   S02 dropout 35%  mC=1.818 a=7.19
##   S03 stagger 15%  mC=0.852 a=13.06   S04 stagger 30%  mC=1.160 a=6.94
##   S05 tau=-0.3     mC=0.418 a=7.35    S06 f2=0.2 (rare event 2, ~11%) mC=0.422 a=17.25
##   S07 Weibull      mC=1.245 a=5.01
## Usage: Rscript R/calibrate.R
##
## Values for Exp B from calibrate_cell() (seed 2026, n = 200000), for the coefficients of
## December 2026 (magnitudes 0.5, 0.5, 0.4 for moderate and 1.0, 1.0, 0.8 for strong signals):
##   moderate clayton 0.5          mC=0.8026 a=9.981
##   moderate gumbel  0.5          mC=0.9069 a=9.085
##   moderate frank   0.2 delta=.5 mC=0.4903 a=8.811
##   moderate frank   0.2 delta=1  mC=0.3598 a=8.835
##   strong   clayton 0.5          mC=0.6530 a=7.128
##   strong   gumbel  0.5          mC=0.7230 a=6.767
##   strong   frank   0.2 delta=.5 mC=0.4400 a=6.517
##   strong   frank   0.2 delta=1  mC=0.3302 a=6.542

source("R/dgp.R")
source("R/scenarios.R")

calibrate_cell <- function(signal, family, tau, delta, n = 2e5, seed = 2026,
                           target_C = 0.20, target_A = 0.15,
                           f2 = 1, baseline = "pc", admin = "fixed") {
  set.seed(seed)
  ## p = 10 is enough: the active variables are among the first 7, and the
  ## AR(1) design gives them the same joint law for any p >= 7.
  L <- gen_latent(n, 10, signal, family, tau, delta, f2 = f2, baseline = baseline, admin = admin)
  if (admin == "stagger") {
    ## nested search: for each mC, the scale a that gives target_A, then mC
    ## that gives target_C (both rates are monotone in their own argument)
    a_for <- function(mC) {
      C <- inv_cumhaz(L$H / mC, L$RC)
      M <- pmin(L$T, C)
      uniroot(function(a) mean(admin_time(L, a) < M) - target_A,
              c(1e-3, 1e3), tol = 1e-10)$root
    }
    drop_rate <- function(mC) {
      a <- a_for(mC)
      C <- inv_cumhaz(L$H / mC, L$RC)
      mean(C < L$T & C < admin_time(L, a))
    }
    mC <- uniroot(function(m) drop_rate(m) - target_C, c(0.02, 50), tol = 1e-10)$root
    return(c(mC = mC, a = a_for(mC)))
  }
  rates <- function(mC) {
    C <- inv_cumhaz(L$H / mC, L$RC)
    M <- pmin(L$T, C)
    a <- unname(quantile(M, 1 - target_A))          # P(min(T, C) > a) = target_A
    c(dropout = mean(C < L$T & C < a), a = a)
  }
  mC <- uniroot(function(m) rates(m)[["dropout"]] - target_C,
                c(0.02, 50), tol = 1e-10)$root
  c(mC = mC, a = rates(mC)[["a"]])
}

check_rates <- function(row, n = 1e6, seed = 2027) {
  set.seed(seed)
  d <- gen_data(n, 10, row$signal, row$family, row$tau, row$mC, row$a, row$delta,
                f2 = row$f2, baseline = row$baseline, admin = row$admin)
  sapply(c(event1 = 1, event2 = 2, dropout = 3, admin = 0),
         function(k) mean(d$status == k))
}

S <- build_scenarios()
## Keep the calibration of cells already in scenarios.csv (same sid and design),
## so that rerunning this script after the revision only calibrates new cells.
if (file.exists("scenarios.csv")) {
  old <- read.csv("scenarios.csv", stringsAsFactors = FALSE)
  key <- function(D) paste(D$sid, D$n, D$p, D$signal, D$family, D$tau, D$delta)
  j <- match(key(S), key(old))
  keep <- !is.na(j) & !is.na(old$mC[j])
  S$mC[keep] <- old$mC[j[keep]]
  S$a[keep]  <- old$a[j[keep]]
  cat("kept the calibration of", sum(keep), "existing cells\n")
}
todo <- which(is.na(S$mC))
for (i in todo) {
  cal <- calibrate_cell(S$signal[i], S$family[i], S$tau[i], S$delta[i],
                        target_C = S$target_C[i], target_A = S$target_A[i],
                        f2 = S$f2[i], baseline = S$baseline[i], admin = S$admin[i])
  S$mC[i] <- cal[["mC"]]
  S$a[i]  <- cal[["a"]]
  r <- check_rates(S[i, ])
  cat(sprintf("%s %-8s %-7s tau=%.1f delta=%.1f f2=%.2f %s %s  mC=%.4f a=%.3f | rates e1 e2 C A %s\n",
              S$sid[i], S$signal[i], S$family[i], S$tau[i], S$delta[i],
              S$f2[i], S$baseline[i], S$admin[i],
              S$mC[i], S$a[i], paste(sprintf("%.4f", r), collapse = " ")))
}
write.csv(S, "scenarios.csv", row.names = FALSE)
cat("wrote scenarios.csv with", nrow(S), "scenarios\n")
