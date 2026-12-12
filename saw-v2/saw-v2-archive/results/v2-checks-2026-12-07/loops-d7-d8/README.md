# Second count of the loop numbers behind C(7) and C(8) (2026-12-07)

`src/indep_loops_c/loopdp.c` (C, written for this check, shares no code with `src/hd_lower_loops.py`):
forward DP over (position, last step) on the points of Z^d with l1 <= n/2, counts in unsigned
128-bit integers. It counts non-backtracking closed walks of length n at 0 that avoid the class's
taboo sites and whose last step is not -e, for L and the six classes SS, ST, TS, TT1, TT2, TT3.

    gcc -O2 -o loopdp loopdp.c && ./loopdp 7 18 > d7.txt && ./loopdp 8 18 > d8.txt   # 8 s and 26 s
    python3 repo_values.py 18 4 7 8     # run in src/: the repo's loop_poly evaluated at d = 4, 7, 8 (160 s)

Result: all 133 numbers (d = 7 and d = 8 for n = 4..18, d = 4 for n = 4..8; L and the six classes)
are identical to the repo's `loop_poly` values. Cloud container, 4 cores; commit of the repo code as
on branch claude/project-thread-a534zo. The class specification (taboo sets and e) is the same
convention as the repo's; it was checked by hand by the referees (Entries 66, 67).
