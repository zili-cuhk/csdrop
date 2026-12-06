#!/bin/bash
# rerun.sh -- full rerun of the simulation studies on an LSF cluster (seadragon).
# Run every command from the repository root:
#
#   bash lsf/rerun.sh preflight        modules, R packages, MATLAB, disk space and the code files
#   bash lsf/rerun.sh smoke            submit the smoke test (one replication of every driver, in smoke/)
#   bash lsf/rerun.sh submit           submit every array with its dependencies
#   bash lsf/rerun.sh status           completeness of every array and the jobs still pending or running
#   bash lsf/rerun.sh resubmit         resubmit the missing tasks of arrays that are no longer running
#   bash lsf/rerun.sh pack             pack the results (without the datasets) into archives
#
# The arrays form one group, "core", with every simulation of the paper. Their queues, wall
# times and dependencies are listed in lsf/rerun/arrays.txt, and the job scripts in
# lsf/rerun/ are written from that table by lsf/rerun/make_lsf.py.
# Job ids are recorded in logs/rerun_jobs.txt, so submit and resubmit can be run again
# safely: arrays that were already submitted are skipped.

set -u
cd "$(dirname "$0")/.." || exit 1
TABLE=lsf/rerun/arrays.txt
JOBS=logs/rerun_jobs.txt
mkdir -p logs
touch "$JOBS"
cmd=${1:-help}
group=${2:-core}

# the module command is a shell function that non-interactive shells may lack
if ! type module >/dev/null 2>&1; then
  for f in /etc/profile.d/lmod.sh /etc/profile.d/modules.sh /usr/share/lmod/lmod/init/bash; do
    [ -f "$f" ] && . "$f" && break
  done
fi

field() {    # field <array> <column>
  awk -F'|' -v n="$1" -v c="$2" 'NR == 1 {for (i = 1; i <= NF; i++) h[$i] = i; next}
                                 $1 == n {print $(h[c])}' "$TABLE"
}
arrays_of() {    # arrays of a group, in the order of the table (data, fits, refits)
  awk -F'|' -v g="$1" 'NR > 1 && ($2 == g || g == "all") {print $1}' "$TABLE"
}
ids_of() { awk -v n="$1" '$1 == n {print $2}' "$JOBS"; }
last_id() { ids_of "$1" | tail -1; }
known() {    # LSF still knows the job (pending, running or recently finished)
  [ -n "$1" ] && ! bjobs "$1" 2>&1 | grep -q "not found"
}
busy() {     # some element of some submission of the array is pending, running or suspended
  local id
  for id in $(ids_of "$1"); do
    bjobs -noheader "$id" 2>/dev/null | awk '{print $3}' | grep -qE 'PEND|RUN|SUSP' && return 0
  done
  return 1
}
job_id() { sed -n 's/^Job <\([0-9]*\)>.*/\1/p' | head -1; }

preflight() {
  echo "== code files"
  if md5sum -c --quiet MANIFEST.md5; then echo "all $(wc -l < MANIFEST.md5) files match MANIFEST.md5"; fi
  awk -F, 'END {print NR - 1, "cells in scenarios.csv (expected 65)"}' scenarios.csv
  echo "== R (lsf/rerun/r_env.sh)"
  local v
  for v in 4.4.3 4.5.1; do
    ( . lsf/rerun/r_env.sh "$v" 2>/dev/null && Rscript -e 'cat(R.version.string, "| glmnet",
        tryCatch(as.character(packageVersion("glmnet")), error = function(e) "MISSING"),
        "| survival", as.character(packageVersion("survival")), "|", .libPaths()[1], "\n")' )
  done
  echo "== MATLAB"
  module load matlab/R2025b 2>/dev/null
  command -v matlab || echo "matlab not found after module load matlab/R2025b"
  echo "== queues"
  bqueues short medium 2>&1 | head -3
  echo "== disk"
  df -h . | tail -1
  echo "The datasets need about 20 GB."
}

smoke() {
  mkdir -p logs/smoke
  bsub < lsf/rerun/smoke.lsf
  echo "When it has finished, the summary is at the end of logs/smoke/<jobid>.out:"
  echo "  tail -60 logs/smoke/*.out"
}

submit() {
  local n d id cond out
  for n in $(arrays_of "$1"); do
    if [ -n "$(last_id "$n")" ] && [ "${FORCE:-0}" != 1 ]; then
      echo "skip $n (submitted before as job $(last_id "$n"))"; continue
    fi
    cond=""
    for d in $(field "$n" after | tr ',' ' '); do
      id=$(last_id "$d")
      if [ -z "$id" ]; then
        echo "$n needs $d, which has not been submitted; submit its group first"; return 1
      fi
      if known "$id"; then cond="${cond:+$cond && }ended($id)"; fi
    done
    mkdir -p "logs/$n"
    if [ -n "$cond" ]; then out=$(bsub -w "$cond" < "lsf/rerun/$n.lsf" 2>&1)
    else out=$(bsub < "lsf/rerun/$n.lsf" 2>&1); fi
    id=$(echo "$out" | job_id)
    if [ -z "$id" ]; then
      echo "bsub failed for $n:"; echo "$out"
      echo "Arrays after $n were not submitted. Run the same command again later;"
      echo "the arrays already submitted are skipped."
      return 1
    fi
    printf '%s\t%s\t%s\t%s\n' "$n" "$id" "$(date '+%F %T')" "all" >> "$JOBS"
    echo "$n -> job $id${cond:+ (starts after $cond)}"
  done
}

status() {
  module load R/4.5.1 2>/dev/null
  Rscript R/rerun_status.R "$1" || return 1
  local n id st
  echo
  echo "Jobs pending or running:"
  for n in $(arrays_of "$1"); do
    for id in $(ids_of "$n"); do
      st=$(bjobs -noheader "$id" 2>/dev/null | awk '{print $3}' | sort | uniq -c | awk '{printf "%s %s  ", $2, $1}')
      [ -n "$st" ] && echo "  $n (job $id): $st"
    done
  done
  return 0
}

resubmit() {
  module load R/4.5.1 2>/dev/null
  Rscript R/rerun_status.R "$1" --quiet || return 1
  local n idx d id cond out wait_for
  declare -A NEW
  while IFS='|' read -r n idx; do
    [ -z "$idx" ] && continue
    if busy "$n"; then echo "$n: still pending or running, not resubmitted"; continue; fi
    cond=""; wait_for=""
    for d in $(field "$n" after | tr ',' ' '); do
      if [ -n "${NEW[$d]:-}" ]; then cond="${cond:+$cond && }ended(${NEW[$d]})"
      elif busy "$d"; then wait_for="$wait_for $d"; fi
    done
    if [ -n "$wait_for" ]; then echo "$n: waits for$wait_for, not resubmitted"; continue; fi
    mkdir -p "logs/$n"
    if [ -n "$cond" ]; then out=$(bsub -J "$n[$idx]" -w "$cond" < "lsf/rerun/$n.lsf" 2>&1)
    else out=$(bsub -J "$n[$idx]" < "lsf/rerun/$n.lsf" 2>&1); fi
    id=$(echo "$out" | job_id)
    if [ -z "$id" ]; then echo "bsub failed for $n:"; echo "$out"; return 1; fi
    NEW[$n]=$id
    printf '%s\t%s\t%s\t%s\n' "$n" "$id" "$(date '+%F %T')" "$idx" >> "$JOBS"
    echo "$n: tasks $idx resubmitted as job $id${cond:+ (starts after $cond)}"
  done < logs/rerun_missing.txt
  [ -s logs/rerun_missing.txt ] || echo "nothing is missing"
}

pack() {
  local d p main sens
  d=$(date +%Y%m%d)
  main=""; sens=""
  for p in results/prop results/prop_gamma results/comp results/liu results/calcheck; do
    [ -d "$p" ] && main="$main $p"; done
  for p in results/path results/pathB results/expD results/expDm results/expF results/expG results/expH; do
    [ -d "$p" ] && sens="$sens $p"; done
  tar czf "rerun_main_$d.tgz" scenarios.csv fit_plan.csv MANIFEST.md5 "$JOBS" $main
  [ -n "$sens" ] && tar czf "rerun_sens_$d.tgz" $sens
  ls -lh rerun_*_"$d".tgz
}

case "$cmd" in
  preflight) preflight ;;
  smoke) smoke ;;
  submit) submit "$group" ;;
  status) status "$group" ;;
  resubmit) resubmit "$group" ;;
  pack) pack ;;
  *) sed -n '2,16p' "$0" | sed 's/^# \{0,1\}//' ;;
esac
