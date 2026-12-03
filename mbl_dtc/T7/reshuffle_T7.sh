#!/bin/bash
# T7 reshuffle (Tony 2026-12-03): get the L=10 gaps (T7.3.1, T7.3.2) done first, split fine, ahead of T7.3.3 and T7.4.
#   A. hold all jobs of sghosh            B. remove the running T7.3.1 / T7.3.2 batches
#   C. submit the split versions          D. release the rest once every split job has started (or after MAXWAIT min)
# Split: one job = one epsilon (T7.3.1: 25 realisations, 254 jobs; T7.3.2: 20 realisations, 2460 jobs), 4 GB, job numbers
# 10001+ (own file names, map in T7/map_T7.3.?s.txt); stitched back into the missing job files on the laptop.
# Run on BAF:   nohup bash ~/local/BAF/mbl_dtc/T7/reshuffle_T7.sh > ~/reshuffle_T7.log 2>&1 &
#   --release-now   skip the wait of D (release right after C)
set -uo pipefail
here=$(cd "$(dirname "$0")" && pwd); MAXWAIT=${MAXWAIT:-180}
OLD='regexp("^mbldtc_grid: L=10, theta=0\.(05|15)$", JobBatchName) || regexp("^mbldtc_win: L=10, theta=0\.(075|125|175|275)$", JobBatchName)'
say(){ echo "$(date '+%F %T') $*"; }

say "A. hold all";               condor_hold "$USER" || { say "hold failed, stop"; exit 1; }
say "B. remove old T7.3.1/T7.3.2: $(condor_q "$USER" -constraint "$OLD" -af ClusterId | sort -u | tr '\n' ' ')"
condor_rm -constraint "Owner==\"$USER\" && ($OLD)" || { say "rm failed, releasing everything, stop"; condor_release "$USER"; exit 1; }
say "C. submit the split versions"
before=$(condor_q "$USER" -af ClusterId | sort -u)
bash "$here/../BAF.sh" T7/jobs_T7.3.1s.txt && bash "$here/../BAF.sh" T7/jobs_T7.3.2s.txt || { say "submit failed, releasing everything, stop"; condor_release "$USER"; exit 1; }
new=$(comm -13 <(echo "$before") <(condor_q "$USER" -af ClusterId | sort -u) | tr '\n' ' ')
say "new clusters: $new"
NEWC=$(for c in $new; do printf 'ClusterId==%s || ' "$c"; done; echo false)
if [[ "${1:-}" != "--release-now" ]]; then
  for (( m=0; m<MAXWAIT; m++ )); do
    idle=$(condor_q "$USER" -constraint "JobStatus==1 && ($NEWC)" -af ProcId | wc -l)
    run=$(condor_q "$USER" -constraint "JobStatus==2 && ($NEWC)" -af ProcId | wc -l)
    (( m % 5 == 0 )) && say "split jobs: running $run, idle $idle"
    (( idle == 0 )) && break
    sleep 60
  done
fi
say "D. release T7.3.3 / T7.4";   condor_release "$USER"
say "done"; condor_q "$USER" -totals 2>/dev/null | tail -2
