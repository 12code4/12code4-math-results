# c = 0.7 band check, n = 15 to 314 (S35)

- **Range:** every line of S31's `work070.tsv` (sha256 `e8ecda8c…4b23`) with n ≤ 314: 276,184 points in 12 blocks of width 25.
- **Method:** `src/hall_dec3/below_n0/pilot090/cert.c` as committed in 88fd6a02 (sha256 `411619e3…5cf4`), gcc -O2, exact integer arithmetic; `drive070.sh 15 478 25`, 4 offsets per block. Machine: cloud container, 4 cores. Wall 12:24–14:33 UTC Dec 4 (`wall.txt`).
- **Stopped** after block 290–314 on purpose: with Lemma VV* (S33) nothing is open for n ≥ 308 (S34, `work070v.tsv`). Blocks from 315 are resumable later as a check that does not use VV*. The partial block 315–339 was moved to `run/partial_n315/` and is not counted.
- **Checks:** `verify070.sh` on the 12 finished blocks: keys equal the work-list lines given to each offset, X = 0 everywhere, no FAILS, empty stderr (bad 0). Every one of the 166,377 lines of S34's `work070v.tsv` is among the certified keys (each with an equal or larger mask).

| points | X | points with C > 0 | max nodes / n² | slowest point | summed time |
|---|---|---|---|---|---|
| 276,184 | **0** | 228,183 | 21.35 at (314, 69025) | 0.570 s at (308, 66411) | 30,461 s |

Totals: S = 201,497,743,010, F = 134,732,882, C = 1,411,157. Raw outputs in the shared folder `erdos-708-general/pilot070/run/` (hashes in `SHA256SUMS.txt`).
