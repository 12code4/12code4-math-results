# Third-program checks (2026-12-06)

Separately written programs for two finite computations of the paper:
- `loc3/`: LOC₃ at c = 1/2 (Appendix on rows below 0.6n²), every n in [163, 5277] and every k separately (exact integer
  arithmetic in C, `__int128`), every n ≤ 20,000 with blocks of k, and the tail conditions at N = 5277 in exact rationals;
  a Python Fraction reference agrees with the C program on the sampled n.
- `lemma_bb/`: F(W) ≥ 109/25 for every 5-antichain (Lemma K5‴): a branch and bound in exact fractions with its own pair
  order and constraint solver; no unresolved leaf at B = 14 and 18; the control at 22/5 leaves exactly the four
  antichains with F < 22/5 (least 275/63); path traces on every 5-antichain with max ≤ 40 and 3000 random ones.

The programs were written from the statements in the paper, not from the lab's programs.
Machine: cloud container, 4 cores (Intel Xeon 2.10 GHz), Linux x86_64; Python 3.13, gcc 13.3 (-O2).
Runtimes are in each output file and in the README of each folder.
