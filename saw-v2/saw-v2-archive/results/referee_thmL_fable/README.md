# Referee outputs: Theorem L, uniform step (Fable checker, 2026-12-07)

Machine: cloud container (4 cores, 15 GB), Python 3.13.18, sympy 1.14.0; base commit 6f4891d1. Nothing ran on the owner's PC.
Code: `src/referee_thmL_fable/` (written before `src/hd_lower_*.py` was read). Run from `problems/saw`:

    python3 src/referee_thmL_fable/loops.py 22 4 results/referee_thmL_fable/loop_polys_N22.json     # 3 s
    python3 src/referee_thmL_fable/brute.py results/referee_thmL_fable/loop_polys_N22.json 2:18,3:12,4:10,6:8   # ~10 min, 1 core
    python3 -u src/referee_thmL_fable/uniform.py results/referee_thmL_fable/loop_polys_N22.json 16 16           # > 15 min (Sturm); stopped by a 900 s limit
    EXTRA=1 python3 -u src/referee_thmL_fable/uniform.py results/referee_thmL_fable/loop_polys_N22.json 16 16   # 1 s
    python3 src/referee_thmL_fable/compare_lead.py results/referee_thmL_fable/loop_polys_N22.json src 16        # 32 s

- `loop_polys_N22.json`: exact loop-count polynomials in d (coefficients low to high), key `kind|n|last-step class`, kinds S, T (taboo sets) and N (no taboo), n = 4..22.
- `brute_big.log`: direct enumeration agrees for d = 2 (n ≤ 18), d = 3 (n ≤ 12), d = 4 (n ≤ 10), d = 6 (n ≤ 8).
- `run_N16_M16.log`: range d ≥ 200 with C = 19, 18.7, 18.4 and d ≥ 2000 with C = 18.5: coefficient test and Sturm root count, all five inequalities. The run was cut by its 900 s limit inside the C = 18.3 case (where the test correctly fails; last line missing).
- `run_N16_M16_extra.log`: further constants by the coefficient test only (the Sturm column prints −1 = not run), and C(d) at d = 200, 300, 500, 1000, 2000.
- `compare_lead.log`: my polynomials equal the lead's `loop_poly` at every d = 3..40, all six classes and L_n, n ≤ 16.
