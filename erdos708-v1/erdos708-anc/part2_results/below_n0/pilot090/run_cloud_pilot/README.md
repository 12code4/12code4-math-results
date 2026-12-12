# c = 0.9 below-n₀ check: cloud pilot, all n ≤ 200

- **Range:** every line of the work list `work090.tsv` with n ≤ 200 (468,851 points); `../run_full/` covers 201 ≤ n ≤ 774.
- **Method:** `cert.c` of `../run_full/` (exact integer arithmetic), three offsets (`full200_0..2.txt`); `recal*` and `samp100_*` are timing and sampling runs on the same program.
- **Files:** `SHA256SUMS.txt` hashes the raw outputs, which are kept in the lab repository (`results/hall_dec3/below_n0/pilot090/run_cloud_pilot/`); `wall.txt` and `recal_time_*.txt` give wall times. Lab notes Entries S24–S25.
