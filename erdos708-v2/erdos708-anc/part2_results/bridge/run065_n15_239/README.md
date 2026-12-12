# Bridge run 065: c = 0.65, n = 15..239

- **List:** `bridge065.tsv` of the lab records (40662 points; SHA-256 in the lab's `bridge/SHA256SUMS.txt`).
- **Method:** `part2_src/band055/cert2.c` (hash-checked, exact integer arithmetic) run by `part2_src/bridge/drive_bridge.sh`, the list split into 4 offsets; cloud VMs, 4 cores (Lab notes Entry Q2); outputs `n*_o*.txt`, hashed in `SHA256SUMS.txt` (raw outputs kept in the lab records).
- **Check:** `verify.txt`: every listed point has exactly one output line, none extra or duplicated, no positive excess, no error output. Total 336 core-seconds (`wall.txt`).
