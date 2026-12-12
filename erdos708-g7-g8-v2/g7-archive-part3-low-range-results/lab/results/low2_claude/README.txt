# results/low2_claude -- g(7) low lane 2: the 61 open M of Entry 202 in [125, 264] (Claude Opus 5.5 agent), 2026-11-28.
# UNREFEREED.  Note: notes/g7-low2-2026-11-claude.md.  Base commit 9700823.  Machine: cloud container (4 vCPU, shared),
# 1 worker process at a time, nice -n 19, every child under timeout (<= 45 min wall), per-M CPU limit 2400 s.
# Code: src/low_scope_claude.py (Entry 202's search + ZV DP, unchanged except env-gated resumability / logging options,
# see its header), src/low2_drive_claude.py (driver, budget 14 400 core-s enforced by getrusage ledger),
# src/low2_summarize_claude.py (table), src/low2_xcheck_claude.py (consistency checks).
#
# counts.txt             search-only pre-pass (mode 'count'), used only to order the M cheapest first
# log_low2_w0.txt        one final line per M: |C|, |Z|, leaves, kill counts, survivors, H_ZV@stage histogram,
#                        search / dp CPU, verdict, wall.  All 61 lines read SETTLED.
# surv_low2_M<M>.txt.gz  every search survivor of M with its H_ZV and peel stage (complete runs only; no partial/ dir
#                        was needed, no h10_* file was written)
# table_low2.txt         per-M table (low2_summarize_claude.py); it re-reads every survivor file and checks its line
#                        count and H histogram against the log line
# xcheck_low2.txt        Entry 202's partial SURV lines at 240 and 264 are subsets of the complete sets with equal
#                        (H, stage); pre-pass counts = run counts at all 61 M; dp_memo = reference DP = logged value
#                        on 400 random survivors (0 mismatches)
# driver_rusage.txt      CPU ledger (getrusage of children + driver self): total 3765.6 core-s
# driver_log.txt         driver events (order, estimates, rc, cpu, wall)
# cpu_low2_w0_*.txt      in-process CPU records of the children (process_time; subset of the ledger)
