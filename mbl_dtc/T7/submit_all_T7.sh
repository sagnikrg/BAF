#!/bin/bash
# T7 fresh submit, in order (Tony 2026-12-03, after his condor_rm of everything): the split L=10 gaps first, then T7.3.3, then T7.4.
#   1. T7.3.1s  254 jobs  (T6.1.4 L=10 gaps, one epsilon x 25 realisations per job)
#   2. T7.3.2s  2460 jobs (T6.1.2 L=10 grid gaps, one epsilon x 20 realisations per job)
#   3. T7.3.3   495 jobs  (T7.2 L=10 gaps)
#   4. T7.4     616 jobs  (L=8 bootstrap bands)
# Same priority -> HTCondor starts them in submission order.   bash ~/local/BAF/mbl_dtc/T7/submit_all_T7.sh
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd)
left=$(condor_q "$USER" -af ProcId 2>/dev/null | wc -l)
if (( left > 0 )); then echo "STOP: $left jobs of $USER still in condor_q (condor_rm them first, or run with --force)"; [[ "${1:-}" == "--force" ]] || exit 1; fi
for f in T7/jobs_T7.3.1s.txt T7/jobs_T7.3.2s.txt T7/jobs_T7.3.3.txt T7/jobs_T7.4.txt; do
  echo "=== $(date '+%T') $f"
  bash "$here/../BAF.sh" "$f" || { echo "STOP: $f failed, later ones not submitted"; exit 1; }
done
echo "=== all submitted"; condor_q "$USER" -totals 2>/dev/null | tail -2
