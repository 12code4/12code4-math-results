# recheck3 — third independent check of λ_hex ≤ 5.6859

Date: 2026-12-04. Machine: cloud VM, 4 cores (single-threaded runs), gcc 13.3, Python 3.13.
Written without reading `src/`, `recheck2/` or `results/` of this problem; only the mathematical description of the method was used.

## Verdict
**[verified]** (exact rational arithmetic) The grammar system has a positive rational vector y with x0·F(y) ≤ y componentwise at x0 = 10000/56859, so **λ_hex ≤ 5.6859**. This holds given that the grammar dominates the DFS encoding (soundness argument in the method; also checked on every derivation up to n = 11, see (c)).

## Results
| item | recheck3 | earlier programs |
|---|---|---|
| entry types (incl. root) | **28** | 28 |
| variables (type, exit) incl. root | **67** (66 without root) | 67 / 66 |
| fixed-point passes to close | 5 | – |
| monomials | 2934 distinct, 4848 counted with multiplicity | – |
| critical growth 1/x_c | **5.685872501** | 5.6858725 |
| root series n = 1..10 | 1, 6, 33, 176, 930, 4884, 25582, 133967, 702397, 3690169 | same |
| n = 11 | 19434535 (vs 11·A(11) = 18876363) | – |

(a) **[verified]** Builder `build.c` (C, 19-bit masks on the radius-2 ball, precomputed translate+rotate tables) gives 28 types / 67 variables. 1/x_c comes from bisection (48 steps) on "Newton from 0 converges to a fixed point with ρ(x·J) < 1" (`certify.py`): x_c ≈ 0.175874502957.

(b) **[verified]** Certificate (`certificate.txt`): y = the fixed point at x1 = 1/5.68588, rounded to denominator 10^12. Exact `Fraction` check plus a second pure-integer check (cleared denominators): PASS. The smallest relative slack 1 − x0·F_v(y)/y_v is 3.517e-6, matching the theoretical 1 − x0/x1 = 3.52e-6. y_root ≈ 5.10085, y_v ∈ [0.033, 5.10]. A second certificate taken at x = 1/5.685873 also passes (slack 4.75e-6). The maximum possible slack is 1 − x0/x_c ≈ 4.84e-6.

(c) **[verified]** Series n ≤ 11 by three routes that agree:
1. from the variable system (`system.py`);
2. a direct derivation-by-derivation simulation of the grammar (`sim.c G`), in translated-only frames, with no rotation, no type table and no variables;
3. brute force (`enum.c`): Redelmeier gives A(n) = 1, 3, 11, 44, 186, 814, 3652, 16689, 77359, 362671, 1716033 (matches). A separate enumerator of the real DFS encoding gives exactly n·A(n) for every n ≤ 11, which confirms the encoding is a bijection onto rooted animals.

The grammar's numbers are ≥ n·A(n) at every n, equal through n = 6 (from n = 7: 25582 vs 25564).

Soundness check (`sim.c R`): it ran the real DFS for all 23,364,410 derivations with n ≤ 11 (Σ n·A(n)), carrying the grammar's known sets alongside. It asserted that every known cell is really tested and that every real child is grammar-allowed: 495,161,230 membership checks, no failures.

(d) **[verified]** Coarse grids:
- Plain rounding of y to denominator 10^6 fails (min slack −5.4e-6). This is expected: the slack per coordinate is ≈ 3.5e-6 × 0.033 ≈ 1.2e-7, smaller than the grid spacing.
- Rounding to 6 significant digits passes (min slack 7.3e-7). Rounding to 5 digits fails.
- A search on the grid itself does find coarse certificates. The method iterates the monotone rounded-up map z ↦ ⌈Q·x0·F(z/Q)⌉/Q from 0 until it reaches a fixed point, which is then an exact certificate on the 1/Q grid (`coarse.py`):
  - **Q = 10^6**: PASS in exact arithmetic after 2108 iterations (`certificate_Q1000000.txt`, y_root = 5.084609, min y = 0.032982).
  - Q = 10^7: PASS.
  - Q = 10^5: the iteration diverges (no certificate).

So the bound survives a 10^-6 grid, and the slack is real but thin: 5.6859 sits only 2.75e-5 above the grammar's critical value.

## Runtimes (single core)
build 0.004 s; enum (A(n) and D(n), n ≤ 11) 2.0 s; sim G 7.7 s; sim R 8.5 s; certify.py 273 s (a slow pure-Python Jacobian inside the bisection); coarse.py 1.1 s.

## Method differences vs the other implementations
- Integer-indexed 19-cell ball with bitmask states, and transformation tables in C instead of dict/set geometry.
- The closure uses whole-system passes with exit-list snapshots (5 passes).
- Independent validation simulates the grammar in unrotated frames, with continuation-passing records. This avoids any shared type normalisation.
- The critical point is found by Newton and a spectral-radius feasibility test.
- The certificate is rounded from the fixed point at a slightly larger x1. Grid certificates come from a rounded-up monotone iteration.

## Files (all in this directory)
`build.c` (grammar → `system.txt`), `system.py` (loader, exact series), `certify.py` (x_c, certificates, exact checks), `coarse.py` (grid certificates), `enum.c` (Redelmeier and real-DFS counts), `sim.c` (grammar simulation G and soundness check R). Certificates: `certificate.txt` (Q = 10^12), `certificate_Q1000000.txt`, `certificate_Q10000000.txt`.

sha256: system.txt 16f2f14d…; certificate.txt 40c770d9…; certificate_Q1000000.txt c61ffdb1….

Reproduce: `gcc -O2 -o build build.c && ./build > system.txt && python3 certify.py system.txt && python3 coarse.py system.txt 1000000 && gcc -O2 -o enum enum.c && ./enum 11 && gcc -O2 -o sim sim.c && ./sim G 11 && ./sim R 11`
