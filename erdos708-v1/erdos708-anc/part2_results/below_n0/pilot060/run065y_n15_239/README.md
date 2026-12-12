# c = 0.65 band check, n = 15 to 239 (S42)

- **Range:** every line of S40's `work065y.tsv` (0.65n² ≤ M < (2/3)n², sha256 `a4a2b55d…db75`; a subset of S37's work065 with contained masks): 26,252 points in 9 blocks of width 25.
- **Method:** `src/hall_dec3/below_n0/pilot090/cert.c` as committed in 88fd6a02 (sha256 `411619e3…5cf4`), gcc -O2, exact integer arithmetic; `drive060.sh 065y`, 4 offsets per block. Machine: cloud container, 4 cores. Wall 16:43–16:51 UTC Dec 4 (`wall.txt`).
- **Checks:** `verify060.sh 065y` (`verify.txt`): keys equal the work-list lines given to each offset, X = 0 everywhere, no FAILS, empty stderr (bad 0); output lines 26,252 = work list.

| points | X | points with C > 0 | max nodes / n² | slowest point | summed time |
|---|---|---|---|---|---|
| 26,252 | **0** | 26,252 | 25.03 at (239, 37130) | 0.289 s at (230, 34476) | 1,720 s |

Totals: S = 15,032,869,674, F = 130,408,540, C = 33,984,603. Raw outputs in the shared folder `erdos-708-general/pilot060/run065y/` (hashes in `SHA256SUMS.txt`, copied here).
