# c = 0.6 band check, n = 15 to 289 (Entries 267, 274)

- **Range:** every line of S40's `work060y.tsv` (0.6n² ≤ M < 0.65n², sha256 `27cea053…ae7b`; completeness checked independently in Entry 272): 121,825 points in 11 blocks of width 25.
- **Method:** `src/hall_dec3/below_n0/pilot090/cert.c` at 88fd6a02 (sha256 `411619e3…5cf4`), gcc -O2, exact integer arithmetic; `drive060.sh 060y`, 4 offsets per block; cloud container, 4 cores. Blocks 15–239: 16:50–18:26 UTC Dec 4; paused (partial block 240–264 discarded, in `run060y/partial_n240/`); blocks 240–289: 20:20–22:28 UTC (`wall.txt`; the 240–264 block shared the machine with two one-core checker jobs).
- **Checks:** `verify060.sh 060y` (`verify.txt`): keys equal the work-list lines given to each offset, X = 0, no FAILS, empty stderr (bad 0); output lines 121,825 = work list.

| points | X | points with C > 0 | max nodes / n² | slowest point | summed time |
|---|---|---|---|---|---|
| 121,825 | **0** | 121,825 | 77.56 at (289, 50115) | 3.799 s at (254, 39004) | 53,153 s |

Totals: S = 185,650,187,445, F = 890,327,226, C = 4,120,696,824. Raw outputs in the shared folder `erdos-708-general/pilot060/run060y/` (hashes in `SHA256SUMS.txt`, copied here). Supersedes `run060y_n15_239_partial/`.
