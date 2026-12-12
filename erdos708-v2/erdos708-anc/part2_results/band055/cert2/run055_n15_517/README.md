# c = 0.55 band check (cert2), n = 15 to 517 (Entries 278, 286, 287, 289)

- **Range:** every line of `work055.tsv` (0.55n² ≤ M < 0.6n², feasible points of the 0.55 band, sha256 `7a3808be…`; built and checked in Entry 276): 484,094 points in 57 blocks (15–289 width 25, 290–517 width 5).
- **Method:** `src/hall_dec3/band055/cert2.c` (sha256 `569a2913…`, commit f58509e9; refereed Entry 279), gcc -O2, exact integer arithmetic; `drive055c2.sh`, 4 offsets per block; cloud containers, 4 cores each.
  - n = 15..419: container A, Dec 5 03:07–21:56 UTC (`wall.txt`).
  - n = 420..434: container H5, Dec 6 01:45–04:00 UTC (`wall_run055_H5.txt`), after two partial attempts here were lost to container resets (no output kept).
  - n = 435..517: container S3, Dec 5 21:15 – Dec 6 02:15 UTC (`wall_run055_h435.txt`).
  - Helper block files copied into the main run dir `erdos-708-general/cert2/run055/` (block tags disjoint).
- **Checks:** `RUN=…/cert2/run055 verify055.sh` (`verify.txt`): per block and offset the output keys equal the work-list lines given to it, X = 0, no FAILS, empty stderr (bad 0); output lines 484,094 = work list.

| points | X | points with C > 0 | max nodes / n² | slowest point | summed time |
|---|---|---|---|---|---|
| 484,094 | **0** | 484,094 | 807.31 at (516, 146445) | 4.532 s at (512, 144200) | 240,537 s |

Totals: S = 16,227,851,567,615, F = 7,051,591,041, C = 395,092,879,948. Hashes of the raw outputs in `SHA256SUMS.txt`.
