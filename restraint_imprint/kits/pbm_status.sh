#!/usr/bin/env bash
# One-shot status of everything running for the PBM paper. Read-only. Usage: bash /mnt/c/Wei/PBM/pbm_status.sh
echo "=== $(date '+%a %d %b %H:%M') ==="
echo; echo "=== M4 MD (lineages not yet complete) ==="
~/miniconda3/envs/pbm_md_gpu/bin/python /mnt/c/Wei/PBM/PBM_MD_M4_v1/pbm_md_m4.py status 2>/dev/null | grep -v -e "not started" -e "complete" || echo "(status failed)"
n_done=$(~/miniconda3/envs/pbm_md_gpu/bin/python /mnt/c/Wei/PBM/PBM_MD_M4_v1/pbm_md_m4.py status 2>/dev/null | grep -c "complete")
echo "complete lineages: ${n_done:-?} of 48"

echo; echo "=== Confirmatory QM v2 (ORCA, QC5) ==="
bash /mnt/c/Wei/PBM/PBM_QM_CONFIRM_v2/run.sh status 2>/dev/null | grep -v libtinfo
for f in ~/pbm_qm_confirm_orca/pilot/*/opt/attempt_*/job.out ~/pbm_qm_confirm_orca/cases/*/opt/attempt_*/job.out; do
  [ -f "$f" ] || continue
  c=$(dirname "$(dirname "$(dirname "$f")")"); [ -f "$c/status.json" ] && continue; [[ "$c" == *__INTERRUPTED_* ]] && continue   # skip finished and set-aside cases
  echo "  running $(basename "$c") $(basename "$(dirname "$f")"): $(grep -c 'GEOMETRY OPTIMIZATION CYCLE' "$f") cycles"
done
echo "  last log lines:"; tail -4 ~/pbm_qm_confirm_orca/run.log 2>/dev/null | sed 's/^/    /'

echo; echo "=== B30 v3 diagnostic ==="
r=$(ls -d /mnt/c/Wei/PBM/pbm_b30_v3.* 2>/dev/null | tail -1); [ -n "$r" ] && echo "  $r" || echo "  not run yet (bash PBM_B30_V3_DIAGNOSTIC_v1/run.sh check, then run)"

echo; echo "=== Machine ==="
uptime | sed 's/.*load/load/'
free -g | awk '/Mem/{print "memory used " $3 " / " $2 " GB"} /Swap/{print "swap used " $3 " GB"}'
echo "processes: $(pgrep -fc pbm_md_m4.py) MD, $(pgrep -fc 'orca job.inp') ORCA jobs, $(pgrep -fc 'xtb start.xyz') xtb"
