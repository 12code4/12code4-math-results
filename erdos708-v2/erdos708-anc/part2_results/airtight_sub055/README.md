# 0.55 band, rows rechecked for the airtight pass (2026-12-06)

Closes the single-checker and unstated-range spots in the sub-band [0.55 n^2, 0.6 n^2) for n <= 596
(for n >= 597 the band is inside Theorem r3:thm:half). Every run: certified at every n, none failing.

- X6C_11_20_60_700.txt: checker A every n in [60,700] (holds on [122,700]); checker B 112 log-uniform n in [527,700].
- D3Y_11_20_100_700.txt: checker A every n in [100,700] (holds on [363,700]); checker B 174 uniform n in [527,700].
- D1L_B_11_20.txt: checker B every n in [97,473] (below the earlier B range [474,16115]).
- D2cL_B_11_20.txt: checker B every n in [134,473].
- D2nL_B_11_20.txt: checker B every n in [269,596] (checker A: every n to 3000, Entry 254).
Each pass at M0 = ceil(c n^2) covers every M in [c n^2, n^2) for that n (rows are monotone in M), hence
also the sub-bands c' = 0.56..0.59.
