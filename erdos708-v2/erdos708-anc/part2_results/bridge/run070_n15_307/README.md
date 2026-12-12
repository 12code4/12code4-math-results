# Bridge run 070: c = 0.70, n = 15..307

- **List:** `bridge070.tsv` of the lab records (268252 points; SHA-256 in the lab's `bridge/SHA256SUMS.txt`).
- **Method:** `part2_src/band055/cert2.c` (hash-checked, exact integer arithmetic) run by `part2_src/bridge/drive_bridge.sh`, the list split into 4 offsets; cloud VMs, 4 cores (Lab notes Entry Q2); outputs `n*_o*.txt`, hashed in `SHA256SUMS.txt` (raw outputs kept in the lab records).
- **Check:** `verify.txt`: every listed point has exactly one output line, none extra or duplicated, no positive excess, no error output. Total 2309 core-seconds (`wall.txt`).
