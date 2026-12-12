# results/r51_claude -- R51, AI referee of Entry 202 (g(7) on 125 <= M <= 440: Lemma NF-G, ST-low, per-M search + ZV DP)
# Claude Opus 5.5 agent, 2026-11-28.  Base commit 9700823.  Note: notes/r51_entry202_referee_claude.md.
# Machine: cloud container (4 vCPU, shared), 1 process at a time, nice -n 19, every run under timeout via
# src/r51_driver_claude.py (copy of R50's driver: ledger cap 7200 core-s, per-run cap 2700 s).
#
# Code (mine): src/r51_low_check_claude.c (R48's checker adapted to M < 441: own G(M), no seeds, NF2 off G(M), optional
#              own NF2' prune), src/r51_tables_claude.py (ST-low list, settled/open audit, survivor dump, comparisons).
# Reused unchanged: src/r50_zvdp_claude.c (R50's independent ZV DP), R48's helpers inside r51_low_check_claude.c.
#
# gs_125_440.txt              G(M) = GS(M; 7) for every M in [125, 440], brute force over factorisations d = u*v
# st_low.txt                  ST-low form for every M: 146 non-ST (55 prime, 91 with p >= 11, p^2 >= 7M), = lane table
# audit.txt                   settled / open lists rebuilt from the lane's raw logs and survivor files; 0 inconsistencies
# c_prune_settled_Mlines.txt  C checker with my NF2' prune on all 109 settled M (per-M lines; SURV lines not kept)
# c_noprune_settled_Mlines.txt  the same with no prune at all (2 955 756 077 leaves)
# cmp_prune.txt, cmp_noprune.txt  survivor sets per M vs the lane: 0 mismatching M (856 816 sets)
# gexempt.txt                 survivors at M with G(M) != {} that need the NF2 exemption: 13 219 at 12 M (245..279)
# dp_summary.txt              item 5: R50's ZV DP on all 856 816 survivors (identical (H, stage)); nobase; ZK-only control
# zk_only_fail_sets.txt       the 656 survivors with H = 10 under ZK / W' only (Theorem ZI), all H <= 9 under ZV
# cpu_ledger.txt              1 357 core-s (incl. a 700 s upper bound for the hand-killed ZK control)
