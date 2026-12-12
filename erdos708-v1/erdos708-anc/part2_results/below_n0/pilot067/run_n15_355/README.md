# c = 2/3 band check, n = 15 to 355 (S41)

- **Range:** every line of S34's `work067.tsv` ((2/3)n² ≤ M < 0.7n², sha256 `27de8076…a8b3`): 156,034 points in 14 blocks (width 25, last 340–355).
- **Method:** `src/hall_dec3/below_n0/pilot090/cert.c` as committed in 88fd6a02 (sha256 `411619e3…5cf4`), gcc -O2, exact integer arithmetic; `drive067.sh 15 355 25`, 4 offsets per block. Machine: cloud container, 4 cores. Wall 14:34–16:43 UTC Dec 4 (`wall.txt`).
- **Checks:** `verify067.sh` (`verify.txt`): keys equal the work-list lines given to each offset, X = 0 everywhere, no FAILS, empty stderr (bad 0); output lines 156,034 = work list.

| points | X | points with C > 0 | max nodes / n² | slowest point | summed time |
|---|---|---|---|---|---|
| 156,034 | **0** | 156,026 | 31.45 at (353, 83074) | 1.108 s at (312, 65367) | 30,559 s |

Totals: S = 222,927,385,550, F = 165,533,537, C = 14,014,519. Raw outputs in the shared folder `erdos-708-general/pilot067/run/` (hashes in `SHA256SUMS.txt`, copied here).
