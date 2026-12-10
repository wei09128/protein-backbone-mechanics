#!/usr/bin/env bash
# Unattended chain (start once, then leave the computer): wait for the M4 MD to finish -> score M4 with the frozen
# scorer -> start confirmatory QM production (DESIGN.json must already exist). Log: ~/pbm_overnight.log
# Start:  setsid nohup bash /mnt/c/Wei/PBM/pbm_overnight.sh > ~/pbm_overnight.log 2>&1 &
set -u
cd /mnt/c/Wei/PBM
log(){ echo "$(date '+%a %d %b %H:%M') $*"; }
[ -f ~/pbm_qm_confirm_orca/DESIGN.json ] || { log "STOP: DESIGN.json missing (run: bash PBM_QM_CONFIRM_v2/run.sh design 5)"; exit 1; }
log "waiting for the M4 MD to finish (checks every 20 min)"
while true; do
  done_n=$(~/miniconda3/envs/pbm_md_gpu/bin/python PBM_MD_M4_v1/pbm_md_m4.py status 2>/dev/null | grep -c "complete")
  running=$(pgrep -fc "PBM_MD_M4_v1/pbm_md_m4.py run")
  [ "$done_n" -ge 48 ] && [ "$running" -eq 0 ] && break
  if [ "$running" -eq 0 ]; then log "WARNING: no MD worker running but only $done_n/48 complete; restarting 8 workers"
    for i in 0 1 2 3 4 5 6 7; do nohup ~/miniconda3/envs/pbm_md_gpu/bin/python PBM_MD_M4_v1/pbm_md_m4.py run --shard $i --nshards 8 > ~/pbm_md_m4/worker8o_$i.log 2>&1 & done
  fi
  sleep 1200
done
log "M4 MD complete (48/48). Scoring with the frozen scorer"
nice -n 10 ~/miniconda3/envs/pbm_m2e_verify/bin/python PBM_MD_M4_v1/pbm_md_m4_score.py > ~/pbm_md_m4/M4_SCORE.log 2>&1 \
  && log "M4 scored: ~/pbm_md_m4/M4_SCORE_SUMMARY.json (log M4_SCORE.log)" || log "M4 scoring FAILED (see ~/pbm_md_m4/M4_SCORE.log); continuing to QM"
log "starting confirmatory QM production, 5 workers x 4 processes"
bash PBM_QM_CONFIRM_v2/run.sh production 5
sleep 120; tail -3 ~/pbm_qm_confirm_orca/run.log
log "chain done; QM production continues in the background"
