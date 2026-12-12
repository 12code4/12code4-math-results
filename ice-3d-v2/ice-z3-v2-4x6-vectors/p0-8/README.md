# Regenerated 4×6 test vectors, blocks p = 0..8 (2026-12-07, 23:38–23:44 UTC)

The 4×6 vectors for p = 0..8 were missing from `/mnt/project-files/ice-z3/run46c/` (p = 9..12 were present). They were regenerated from the all-ones vector with `src/ice_tw.c` (TWIST=0), stopping once the approximate CW max was below 0.99999·5200017809.554 (one iteration each), and evaluated exactly with `check5tw/tw.c` at b = 0 (identical to check4/tw.c, validation (a) in check5tw/RESULTS.md).

- Exact maxima of p = 0..8 are all below 2.19·10⁹; combined with the original exact certificates of p = 9..12 (`check4/out46c/` on origin/claude/project-thread-5jlk2l), `finalize.py 24` gives max = 5200017809.5542893 from p = 12 and **D = 2.5399989357**, unchanged (`FINAL46.txt`).
- New vectors committed in `vectors/` (9.8 MB) with `SHA256SUMS_p0-8` (sha256sum -c OK); a copy in `/mnt/project-files/ice-z3/run46c/` was dropped by full project storage. The original p = 9..12 vectors are committed in `../r46-original-p9-12/`. They differ from the hashes of the lost files in `results/r46/SHA256SUMS`; that file needs the new lines for p = 0..8.
- Status: [verified, exact; one run, this session].
