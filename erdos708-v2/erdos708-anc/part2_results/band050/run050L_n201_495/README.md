# Strip n²/2 ≤ M < 0.55n² on work050L (cert2g), n = 201 to 495 (Entries 284–286, 289, 293)

- **Range:** every line of `work050L.tsv` with 201 ≤ n ≤ 495 (feasible strip points left open after the certified rows of Entry 282 and the lever of Entries 284–285; file `/path/to/runs/lever050/work050L.tsv`, sha256 `1a82c6903d44fa79ff4a98c7e32e4848d36de77535a7f21722390b7d41335756`, rebuilt byte-identical by the Entry 285 referee): 552,404 points in 59 blocks of width 5. work050L has no line with n ≥ 500; its lines with n ≤ 200 were certified by cert2 on work050 (Entry 282 item 3).
- **Method:** `src/hall_dec3/band055/cert2g.c` (sha256 `732952f1b344fa1c…`; cert2.c, refereed Entry 279, plus one buffer-guard line, Entry 286), gcc -O2, exact integer arithmetic; `src/hall_dec3/band050/drive050Lg.sh`, 4 offsets per block, a block marked done only if all four exit 0. Every START line in the wall files reports the same binary hash `1bfb9f5fc661bf13`. Cloud containers, 4 cores each, Dec 5 19:51 UTC – Dec 6 06:45 UTC.
- **Who ran what** (shared pool `pool050L.sh`, claims in `pilot050/claims050L/`, one run dir per worker; blocks copied into `pilot050/run050L`, tags disjoint):
  - container A: n = 201..285 (17 blocks, `wall.txt`);
  - containers S1: 286, 326, 341, 386, 396; S2: 291, 461; S3: 311, 336, 371, 391; S4 (two run dirs): 321, 346, 491 and 436, 441, 446, 451;
  - containers H5: 306; H6: 351, 416, 476; H7: 316, 411, 456; H8: 296, 381, 421, 466; H9: 301, 331, 356, 431; H10: 361, 426, 481; H11: 376, 401, 486; H12: 366, 406, 471 (block starts; each block is start..start+4).
  - n451_455 was also run by H5; its output matched S4's apart from per-point times, and S4's copy was used.
- **Checks:** `verify050Lg.sh 201 495` (`verify.txt`): per block and offset the output keys equal the work-list lines given to it, X = 0 (only (15,114) and (15,117) are exempt, both outside this range), no FAILS, nonzero exits fail a block; bad 0; output lines 552,404 = work list.

| points | X | points with C > 0 | max nodes / n² | slowest point | summed time |
|---|---|---|---|---|---|
| 552,404 | **0** | 552,404 | 2498.85 at (495, 122515) | 9.039 s at (476, 114070) | 799,590 s |

Totals: S = 72,409,954,404,562, F = 13,092,128,331, C = 1,403,167,363,294. Hashes of the raw outputs (59 blocks × 4 offsets × .txt/.err/.rc) in `SHA256SUMS.txt`.
