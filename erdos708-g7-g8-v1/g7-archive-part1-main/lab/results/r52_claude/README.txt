R52 (Claude Opus 5.5 agent, 2026-11-28): second referee of Theorem ZV, Lemma NF, Lemma NF-G.
Note: notes/r52_nf_zv_second_referee_claude.md.  Base commit ea7aa70.  Machine: cloud container (4 vCPU, shared),
1 process at a time, nice -n 19, every run under timeout, ledger cpu_ledger.txt (cap 5400 core-s; used 4437 core-s).

Code (new, src/): r52_lib_claude.py (own exact h, W' kappa, kappa^V, c^V, c^PV, Theorem ZV DP; no lab code),
r52_ledger_claude.py (budget), r52_zvbrute_claude.py, r52_xcheck_claude.py, r52_rv7cmp_claude.py,
r52_nf_claude.py, r52_survdp_claude.py.  Lab code used only as exact oracles / comparison: src/rv7_brute.c
(Entry 102's exact window maximum, compiled to a temporary binary, sha256 cc2d0b46...), src/r40_check_claude.py
(all_h, h_enum), src/l3_zv_claude.py (sha256 22a245f4..., compared against, and used for bulk DP in rv7cmp).

Files (command in the header line of each):
  xcheck.txt          own exact h = R40 h_enum = R40 all_h (2 488 subsets); 'full D only' control fails on
                      Entry 187's S = {3,6,9,18,21}, T = {6,18} (192 of 3000 offsets); own DP = l3_zv_claude.dp on
                      400 random sets x (base, no base), 0 mismatches.
  zvbrute_exh.txt     ZK/ZV/PV/W'-peel/DP rows, every A subset of [2,L] with max L, L = 8..14, n = 3..5, offsets x < 24.
  zvbrute_mix.txt, zvbrute_smooth.txt, zvbrute_pq.txt   random sets, random + adversarial windows.
  rv7cmp_exh7.txt     Theorem ZV DP (no base; base) vs exact max over ALL windows (rv7_brute), all 7-sets with
                      max M <= 15 and part of M = 16 (5 800 sets).
  rv7cmp_exh6.txt     same, all 6-sets with max M <= 19 and part of M = 20 (19 800 sets).
  rv7cmp_dense7.txt   same, 1 000 random 7-sets of composites in [M/4, M], M in [24, 48].
  nf_gs.txt           GS(M; 7) for 125 <= M <= 5000 by a closed form (own), vs Entry 202's table and GS = {} >= 441.
  nf_logic.txt        ST-low count (146); NF-G NF2' case split on 20 000 constructed sets.
  nf_cert.txt         real-size (M 125-600) exact h on 48 windows of 9 few-prime sets: NF's chained steps + DP.
  survdp.txt          own DP re-decides 5 low-range survivors needing a peel (all logged H = 9): equal.
