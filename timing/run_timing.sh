#!/bin/bash
# Computing time of all methods on one computer (Web Table in Web Appendix D.5).
# Scenarios A15 and A21 (n = 600, moderate signal, Frank tau0 = 0.5, p = 10 and 40),
# replicates 1..REPS: the same data sets as the main simulation. Run from this folder:
#   bash run_timing.sh                 5 replicates per scenario
#   REPS=20 bash run_timing.sh         the 20 replicates reported in the Web Table
#   GRID=0 bash run_timing.sh          without the association grid (sensitivity analysis)
#   MATLAB=/path/to/matlab bash run_timing.sh
#   bsub < timing_seadragon.lsf        the same as one LSF job on one core
set -euo pipefail
cd "$(dirname "$0")"
REPS=${REPS:-5}
GRID=${GRID:-1}
export REPS GRID
# one thread for every numerical library, as in the cluster jobs
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1

if [ -z "${MATLAB:-}" ]; then
  app=$(ls -d /Applications/MATLAB_R20*.app 2>/dev/null | sort | tail -n 1 || true)
  if [ -n "$app" ]; then MATLAB="$app/bin/matlab"; else MATLAB=matlab; fi
fi
command -v Rscript > /dev/null || { echo "Rscript not found on PATH"; exit 1; }
command -v "$MATLAB" > /dev/null || { echo "MATLAB not found. Run as: MATLAB=/path/to/matlab bash run_timing.sh"; exit 1; }
Rscript -e 'for (p in c("survival", "glmnet")) if (!requireNamespace(p, quietly = TRUE)) stop("please install the R package ", p)'

W=work
rm -rf "$W" timing_summary.txt timing_summary.csv machine_info.txt timing_local_results.zip
mkdir -p "$W"
cp -R ../R ../matlab ../fit_plan.csv timing_matlab.m "$W"/
awk -F, -v OFS=, -v reps="$REPS" 'NR == 1 {print; next} $1 == "\"A15\"" || $1 == "\"A21\"" {$11 = reps; print}' \
  ../scenarios.csv > "$W/scenarios.csv"
[ "$(awk 'END {print NR}' "$W/scenarios.csv")" = 3 ] || { echo "could not build scenarios.csv"; exit 1; }

{
  echo "date: $(date)"
  echo "os: $(sw_vers -productName 2> /dev/null || uname -s) $(sw_vers -productVersion 2> /dev/null || uname -r) $(uname -m)"
  echo "cpu: $(sysctl -n machdep.cpu.brand_string 2> /dev/null || grep -m 1 'model name' /proc/cpuinfo 2> /dev/null | cut -d: -f2)"
  echo "cores: $(sysctl -n hw.physicalcpu 2> /dev/null || nproc) physical"
  echo "memory_GB: $( (sysctl -n hw.memsize 2> /dev/null | awk '{printf "%d", $1 / 1073741824}') || awk '/MemTotal/ {printf "%d", $2 / 1048576}' /proc/meminfo)"
  echo "host: $(hostname)"
  echo "R: $(Rscript -e 'cat(R.version.string, "| glmnet", format(packageVersion("glmnet")), "| survival", format(packageVersion("survival")))')"
  echo "replicates: $REPS, association grid: $GRID"
} > machine_info.txt
cat machine_info.txt

start=$(date +%s)
cd "$W"
echo "== 1/3 data sets and lasso comparators (R)"
for sid in A15 A21; do
  Rscript R/generate.R --sid "$sid" --from 1 --to "$REPS"
  Rscript R/run_comparators.R --sid "$sid" --from 1 --to "$REPS" --methods CS_LASSO,FG_LASSO
done
echo "== 2/3 CopCR, CR-GSELO, MPL, Full, Oracle, and the association grid (MATLAB, one thread)"
"$MATLAB" -nodisplay -nosplash -singleCompThread -batch "cd('$(pwd)'); timing_matlab" ||
  echo "The MATLAB step failed (see the messages above). The zip file will still collect what was written."
echo "== 3/3 summary"
Rscript ../summarize_timing.R ../cluster_reference.csv ../cluster_supports.csv | tee ../timing_summary.txt ||
  echo "The summary step failed. The raw results are in work/results."
cd ..
keep=$(ls -d timing_summary.txt timing_summary.csv "$W/matlab_version.txt" "$W/results" 2> /dev/null || true)
if command -v zip > /dev/null; then
  out=timing_local_results.zip; zip -qr "$out" machine_info.txt $keep
else
  out=timing_local_results.tgz; tar czf "$out" machine_info.txt $keep
fi
echo "total wall time: $(( $(date +%s) - start )) s"
echo "Done. Summary in timing_summary.txt and timing_summary.csv, all results in $out"
