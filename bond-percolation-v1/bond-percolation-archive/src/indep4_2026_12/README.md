# indep4 (2026-12): independent re-check of five bond substitution certificates

Written from the mathematical definitions (notes and journal only); no code under `src/`, `tests/` or `ledger/`
was opened and nothing from the repo is imported. Certificate parameter values are copied from the logs/json
named in each result log. Note: `notes/indep4-bond-recheck-2026-12-claude.md`. Results: `results/indep4_2026_12/`.

## Files
- `glue.c`: frontier DP over connectivity states of a region given as a sequence of cells (unit tiles, bonds or
  random-partition pieces), exact integer weights modulo primes < 2^62 (Montgomery), Garner digits out.
- `ncflow.c`: NC(n) and its cover arcs (`poset`); Dinic max-flow for the Strassen certificate with the bottom
  node removed, flow on every arc and a min-cut up-set out (`flow`).
- `common.py`: exact unit laws (brute force, `fractions`), CRT reconstruction (gmpy2), W = floor(2^59 w),
  dominance driver, independent integer re-check of the flow, exact deficit of the min-cut up-set.
- `geom488.py`: (4,8^2), wedge-T reference, regions BkxL, geometry checks, generator crit.
- `geom4612.py`: (4,6,12), B-centred T-reference (cores + pieces), region F, geometry checks, generator crit,
  certificate cases (json read for x law, tips_xy, piece law, crit, mu).
- `validate.py`, `validate4612.py`: engine validation (flow vs all up-sets of NC(4), NC(5); glue vs brute force;
  geometry; crit specialisations; published B2x2 certificates via `run_cert.py`).
- `crosscheck_b4x3.py`: B4x3 laws from two different decompositions/orders, compared mod two primes.
- `run_cert.py`: one log per certificate (VERIFIED/NOT VERIFIED, control, runtime, memory, source hashes).

## Build and run (python 3.13, numpy, gmpy2, sympy from the repo `requirements.txt`; gcc)
```
cd problems/percolation/src/indep4_2026_12
gcc -O2 -march=native -o glue glue.c
gcc -O2 -o ncflow ncflow.c
python3 validate.py all                      # ~2.5 min
python3 run_cert.py 488_B2x2_lower 488_B2x2_upper 488_B3x3_lower 4612_F_lower 4612_F_upper   # ~3 min
flock /home/user/heavy.lock nice -n 19 python3 run_cert.py 488_B4x3_upper     # ~5 min, ~5 GB
flock /home/user/heavy.lock nice -n 19 python3 run_cert.py 488_B4x3_lower     # ~5 min, ~5 GB
flock /home/user/heavy.lock nice -n 19 python3 crosscheck_b4x3.py             # ~1.5 min
INDEP4_PIECE_READING=a INDEP4_LOG_SUFFIX=_pieceReadingA python3 run_cert.py 4612_F_upper   # other orientation
```
Scratch files go to `$INDEP4_WORK` (default `/tmp/indep4_work`); logs to `results/indep4_2026_12/`.
