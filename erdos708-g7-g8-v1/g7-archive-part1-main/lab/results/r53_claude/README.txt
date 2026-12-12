# results/r53_claude -- R53, AI referee of Entry 207 (g(7) low lane 2: the 61 open M of Entry 202 in [125, 264])
# Claude Opus 5.5 agent, 2026-11-28.  Base commit c99d81a.  Note: notes/r53_entry207_referee_claude.md.
# Machine: cloud container (4 vCPU, shared), <= 2 processes (one 2.3 s overlap of 3, see note), nice -n 19, every run
# under timeout via src/r53_driver_claude.py (copy of R51's driver, ledger cap 9000 core-s, per-run cap 2700 s).
#
# Code (mine): src/r53_tables_claude.py (audit, C-vs-lane comparison, DP dump and comparison), src/r53_driver_claude.py.
# Reused unchanged: src/r51_low_check_claude.c (R51's independent C checker, sha256 a65a7c18...6f21),
#                   src/r50_zvdp_claude.c (R50's independent ZV DP, sha256 1d9ef593...7092); gcc -O2.
#
# audit.txt              item 1-2: Entry 202 open list rebuilt from the raw logs (61 M), = Entry 207's M list; Entry 207's
#                        61 final log lines all SETTLED, gzip streams intact, counts / histograms / shapes consistent;
#                        [125, 440] = 146 non-ST + 109 (Entry 202) + 61 (Entry 207), each M exactly once
# c_prune_Mlines.txt     item 3: R51 C checker with its NF2' prune, per-M lines, all 61 M (SURV lines kept outside the repo)
# c_noprune_Mlines.txt   the same with no prune at all: 1 185 631 833 six-cliques
# cmp_prune.txt, cmp_noprune.txt   per-M survivor sets, |C|, |Z|, NF0 / NF2 / SM kills vs Entry 207: 0 mismatching M
# fingerprints.txt       md5 of the sorted survivor lists (lane = C prune = C no prune) and of the DP input / output
# dp_base_summary.txt    item 4: R50 ZV DP on all 1 613 809 survivors, with and without g(n) base bounds
# cmpdp_base.txt         base DP (H, stage) = lane's logged value on every set (output byte-identical to input)
# cmpdp_nobase.txt       without base bounds: max H = 9 still; 5 261 sets change (H, stage), first 20 listed
# zk_control_and_misc.txt  ZK-only control (Theorem ZI, no ZV/PV) on all 316 554 H = 9 sets: 2 170 stay at H = 10
# zk_only_fail_sets.txt  those 2 170 sets (all H <= 9 under Theorem ZV)
# cpu_ledger.txt         child CPU per run
