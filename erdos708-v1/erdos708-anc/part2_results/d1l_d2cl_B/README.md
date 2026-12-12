# Checker B, every n, rows D1L and D2cL at c = 11/20 and c = 1/2 (2026-12-06)

Second checker for rows D1L and D2cL (Lab notes Entry 295).

- Program: part2_src/d1l_d2cl_B/every_n.py driving part2_src/band070/d3l_B.py (checker B, mpmath
  interval arithmetic, 30 digits, written from the note's (C1L)/(C2L), not from checker A). For each n it re-uses
  the last certified grid point and otherwise certifies a candidate picked by checker A's float prefilter
  (d3l_A.fl_cands, which certifies nothing). M0 = c n^2 exactly.
- Ranges and result: certified PASS at every n, none uncertified.
  - D1L  c=11/20  n in [474, 16115]: 15642 of 15642, 254 s
  - D2cL c=11/20  n in [474, 16115]: 15642 of 15642, 245 s
  - D1L  c=1/2    n in [597, 16115]: 15519 of 15519, 250 s
  - D2cL c=1/2    n in [597, 16115]: 15519 of 15519, 249 s
- Machine: cloud container (4 cores, 4 runs in parallel), commit 8b0be498.
