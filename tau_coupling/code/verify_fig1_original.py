"""Runs the original Figure 1 fit runner (code/original/PBM_FIGURE1_UNIFIED_v1/run.py, sha c0fd2d8c) unmodified on the slim
atlas export (D002, columns renamed res_seq -> res_idx), with an evidence/ folder built only from archived files:
partition (D038), test_structure_errors and tuning (RETURN_TO_CHAT_1), selection from D007's SUMMARY. The manifest's
csv_sha256 names the slim file, because the full 90-column D001 is only on the workstation. Run on 2026-12-01 (TC-S21)."""
import sys, runpy
kit = sys.argv[1]; sys.path.insert(0, kit)
sys.argv = ['run.py', '--csv', sys.argv[2], '--output', sys.argv[3]]
runpy.run_path(kit + '/run.py', run_name='__main__')
