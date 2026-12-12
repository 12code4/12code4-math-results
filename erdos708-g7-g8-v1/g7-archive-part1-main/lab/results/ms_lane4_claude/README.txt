# results/ms_lane4_claude -- lane "g(7) Lemma MS, lane 4" (Claude Opus 5.5 agent), 2026-11-28. UNREFEREED.
# Note: notes/g7-ms-lane4-2026-11-claude.md.  Base commit c21fcfe.  Machine: cloud container (4 vCPU, shared), 2 processes,
# nice -n 19, timeout 3500 s.  Code: src/ms_lane4_drive_claude.py (driver; calls largeM3_ms_claude.check_M unchanged and
# largeM_nfsample_claude.staged = refereed ZV DP), src/ms_lane4_summarize_claude.py.
# Range: every M in [448, 3499] (3 052 M), the 126 open part-B M first, then top down.  Runtime 03:13-04:04 UTC,
# 2 857 core-s in all (ledger cpu_*.txt).
open_partb_reconstructed.txt  240 open part-B M (line 1: count) reconstructed from the run files (see note section 1)
queue.txt                     run order
log_w0.txt, log_w1.txt        one line per M (kind, |C|, |Z|, seeds, leaves, survivors, NF kills, ZV histogram, verdict)
surv_w0.txt, surv_w1.txt      every search survivor with H_ZV and peel stage
table_448_3499.txt            per-M table and totals (ms_lane4_summarize_claude.py)
open126_settled_MS.txt        the 126 open part-B M in [448, 3499]; Lemma MS holds at each
xcheck_z_30.txt, xcheck_dfs.txt  independent cross-checks (largeM3_xcheck_claude.py)
timing_sample.txt             pre-run timing at 9 M
cpu_*.txt                     CPU ledger
