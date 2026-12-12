# 441 ≤ M ≤ 447 by the low-range route (verification round, 2026-11-28)

Purpose: close [441, 447] by the same route as [125, 440] (Lemma NF with G(M) = ∅, Corollary ST-low, per-M search,
Theorem ZV DP), so that the proof uses one route on [125, 447] instead of the older per-M part-B chains.

Code (lab commit a091453, unchanged, run from a scratch copy):
- search + DP: `src/low_scope_claude.py run v447 0 1 3000 1500 441 442 444` (LOWSCOPE_STOP_H10=1, LOWSCOPE_SURV_PER_M=1);
  `gs 400 520` prints G(M) = GS(M; 7) = ∅ for every M in [400, 520]; `count` shows 443, 445, 446, 447 are not of ST-low form.
- independent search: `src/r51_low_check_claude.c`, `run 1 800 441..447` (pruned) and `run 0 800 441..447` (no prune).
- independent DP: `src/r50_zvdp_claude.c` on all 2 495 survivors (with and without g(n) base bounds).

Results [verified, exhaustive per M]:
- 443, 445, 446, 447: not of ST-low form (no 7-set with h ≥ 10 has this max).
- 441: 36 survivors; 442: 2 106; 444: 353. Survivor sets identical in all three searches (2 495 sets).
- H_ZV: 7 / 8 / 9 for 552 / 1 574 / 369 sets (3 need the pair peel); max H = 9, also without base bounds.
- Validity above 440: ST-low needs 11³ > M and s ≤ M/121 ≤ 3 (true for M < 484); the Python prune needs
  7·11·13 > M (true); R51's no-prune run agrees anyway.

Compute: 6.6 s (Python) + 1.2 s (C) + 0.4 s (DP), cloud container, nice 19.
