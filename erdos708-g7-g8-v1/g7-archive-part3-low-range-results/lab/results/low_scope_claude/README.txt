# results/low_scope_claude -- g(7) on 125 <= M <= 440, scoping lane (Claude Opus 5.5 agent), 2026-11-28.  UNREFEREED.
# Note: notes/g7-low-scope-2026-11-claude.md.  Base commit a595c4a.  Machine: cloud container (4 vCPU, shared),
# <= 2 processes, nice -n 19, every run under timeout (<= 30 min).  Code: src/low_scope_claude.py (search + ZV DP
# driver), src/low_scope_summarize_claude.py (table).  Search code reused unchanged from src/largeM3_ms_claude.py
# (structured, pack2 / pair_pack_struct, Elt); ZV DP = src/l3_zv_claude.py via largeM_nfsample_claude.staged, or its
# subset-memoised copy low_scope_claude.dp_memo (LOWSCOPE_MEMO=1, default in the sweep and p4).
#
# Runs (log_<run>_w<k>.txt one line per M; surv_<run>_w<k>.txt.gz every search survivor with H_ZV and peel stage):
#   val    M 448, 450, 476: survivor sets identical to results/ms_lane4_claude (Entry 200), same H histograms
#   p1     M 440, 432, 420, 400            plain DP
#   p2     M 360, 343, 300, 252            plain DP (252 hit the 300 s per-M limit: INCOMPLETE_DP, redone in p4)
#   p3     M 126, 150, 200 (240 killed)    plain DP; killed by hand during M 240 (old code), 240 not settled
#   p4     M 252                           memo DP
#   sweep  every ST-low-form M in [125, 440] not in p1-p4 (queue_sweep.txt, top down, 2 workers, shared CPU cap
#          4700 core-s); w0 stopped at the cap before M 216; w1 killed by its 1800 s timeout during M 264
#          (264's SURV lines in surv_sweep_w1 are partial; 264 is NOT settled)
# cmp_memo_p2.txt     dp_memo-based staged == reference staged == logged value on 400 sampled survivors: 0 mismatches
# xcheck197_432.txt   Entry 197's unchanged largeM3_ms_claude.check_M (no NF2' prune) at M = 432: identical 479
#                     survivor sets (G(432) is empty and beta(432) = 0, so its enumeration is complete there)
# table_125_440.txt   per-M status: NOSTRUCT (146 M), SETTLED (109 M), NOTRUN (61 M); every M in [265, 440] settled
# cpu_*.txt           CPU ledger (two *_extra files are upper-bound estimates for killed runs); total 5165 core-s
