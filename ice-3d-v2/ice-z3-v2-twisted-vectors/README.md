# Regenerated test vectors for the twisted cross-section Λ = ⟨(4,0),(2,6)⟩ (2026-12-07)

The original vectors (`/mnt/project-files/ice-z3/tw46/`, JOURNAL Entry 9) were found missing on 7 Dec. On the coordinator's go-ahead they were regenerated in a 4-core cloud container (branch claude/project-thread-u4svzv), 22:07–23:37 UTC.

- Program A with twist: `src/ice_tw.c` from origin/claude/project-thread-5jlk2l, unchanged, built with `gcc -O3 -march=native -fopenmp -frounding-math -fno-fast-math -ffp-contract=off`. Start vector: all ones (no stored vectors). Middle block p = 12: 14 iterations, stop at gap ≤ 2e-10 (`log_p12.txt`). Blocks p ≤ 11: stop at 0.99999·top, ≤ 2 iterations (`drive.log`).
- Certified (FE_UPWARD) top: CW_UPPER 0x1.35d43a6786738p+32 = 681321211825383/2^17 ≈ 5198068327.5252; CW lower (nearest) 5198068327.4991; blocks p ≤ 11 at most 4944686999.76 (p = 11).
- Exact evaluation: checker's `check5tw/tw.c` (unchanged), `tw_omp cert 4 6 2 p v exact/p`, p = 0..12, then `finalize.py 24`: max = 42068301088378952274179383/8093064276515156 ≈ 5198068327.5251843 (p = 12), **D = 2.5399592517** (D²⁴ ≥ max, (D − 1e-10)²⁴ < max), the same D as the lost run. All 13 headers: no nonpositive, clamped or inexact entries, no zero rows. Blocks 13..24 by complementation.
- Status: [verified, exact; one exact run of the checker's program on these vectors, launched by this session; not yet rerun by a second session or referee].
- Vectors (75 MB, 13 files, largest 21.6 MB) are committed in `vectors/` with `SHA256SUMS` (sha256sum -c OK). A copy put in `/mnt/project-files/ice-z3/tw46/` on 7 Dec was later dropped by full project storage, so git is the record.
