# R environment of the full rerun on seadragon, sourced by the R job scripts:
#   . lsf/rerun/r_env.sh 4.4.3    (cells A, B, H, S and the calibration, as in the first runs)
#   . lsf/rerun/r_env.sh 4.5.1    (cells P, V, L, M, N)
# It loads the R module and points R to the personal library that holds glmnet 5.1 built
# under the same R version, whatever R_LIBS_USER the submitting shell had.
case "$1" in
  4.4.3) RLIB=$HOME/R/csmGmm_LD_lib_R441 ;;
  4.5.1) RLIB=$HOME/R/lib ;;
  *) echo "r_env.sh: unknown R version '$1'" >&2; return 1 ;;
esac
module load "R/$1" || return 1
export R_LIBS="$RLIB" R_LIBS_USER="$RLIB"
