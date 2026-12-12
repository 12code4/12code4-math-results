# Bridge run at the infeasible M of the 0.55 band, n = 15 to 473 (Entries Q6 on branch fni7on, 289, 290)

- **Range:** every line of `bridge055.tsv` (sha256 `51fa9a85…`): the (n, M) with 0.55n² ≤ M < 0.6n², 15 ≤ n ≤ 473, M ∉ GS(M; 2n−2) and some violator type not closed by a proof row. 740,227 lines, 19 blocks of width 25 (last 465–473).
- **Method:** `src/hall_dec3/band055/cert2.c` (sha256 `569a2913…`, refereed Entry 279), exact integer piece-SDR search; `src/hall_dec3/bridge/drive_bridge.sh 055` the lab branch; cloud VMs, 4 cores each.
  - n = 15..414: gap-smooth thread, Dec 5 09:35 – Dec 6 01:54 UTC (`wall.txt`; its Journal Entry Q6).
  - n = 415..439: helper S1, Dec 5 21:15 – Dec 6 02:10 UTC (`wall_run055_h415.txt`).
  - n = 440..473: helper S2, Dec 5 21:15 – Dec 6 04:18 UTC (`wall_run055_h440.txt`).
  - Helper block files copied into `erdos-708-general/bridge/run055/` (block tags disjoint) on Dec 6 04:23 UTC.
- **Checks:** `verify_bridge.sh 055` (fni7on commit dff3287d) on the merged dir (`verify.txt`): list 740,227, outputs 740,227, missing 0, extra 0, mask mismatch 0, duplicates 0, X > 0 at 0 points, nonempty .err 0; summed time 405,954 core-s. Hashes of the raw outputs in `SHA256SUMS.txt`.
