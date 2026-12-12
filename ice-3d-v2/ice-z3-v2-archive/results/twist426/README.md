# Twisted 24-site cross-section Λ = ⟨(4,0),(2,6)⟩: W ≤ 2.5399592517

Date 2026-12-07 (UTC 14:00–16:05), 4-core cloud VM, branch claude/project-thread-5jlk2l. See JOURNAL Entry 9 (and AI referee 9 there).

Λ has no nonzero vector of ℓ¹-norm ≤ 2 (its vectors are (4x+2y, 6y); y ≠ 0 gives norm ≥ 6, y = 0 gives norm ≥ 4), so Theorem T (`notes/twisted.md`) gives W ≤ ρ(T_Λ)^{1/24}.

## Lead: program A with twist (`src/ice_tw.c`, FE_UPWARD Collatz–Wielandt)
- Build: `gcc -O3 -march=native -fopenmp -frounding-math -fno-fast-math -ffp-contract=off -o ice_tw ice_tw.c -lm`
- Start vectors: the untwisted 4×6 vectors (`/mnt/project-files/ice-z3/run46c/`), copied to `b2_v_p<p>.bin`; for p = 12 first 3 iterations by `tw46scan.sh` (b = 1 run was stopped unfinished), then `drive_tw46.sh` (stop at gap ≤ 2e-10 in p = 12; early stop at 0.99999·top in p ≤ 11).
- Outputs `out/out_p*.txt`, `out/log_p*.txt`, `drive_tw46.log`. Top: p = 12, CW_UPPER 0x1.35d43a678724bp+32 = 5450569694605899/2^20 ≈ 5198068327.5279036; CW lower (nearest rounding) ≈ 5198068327.5048, relative gap ≈ 4.4e-12. Blocks p ≤ 11: at most 4924721666.43 (p = 11).
- Vectors (75 MB) stay in `/mnt/project-files/ice-z3/tw46/b2_v_p*.bin`; `SHA256SUMS` here.

## Exact evaluation: checker's program (`check5tw/tw.c`, exact __int128)
- `./tw_omp cert 4 6 2 p /mnt/project-files/ice-z3/tw46/b2_v_p$p.bin exact/p$p` for p = 0..12, then `python3 finalize.py 24 exact/p*.cand` → `exact/FINAL.txt`.
- Max over p = 0..12 = 682888481684293190782367/131373510053313 ≈ 5198068327.52789032 (p = 12), D = 2.5399592517 (D^24 ≥ max, (D − 1e-10)^24 < max). The lead's fraction gives the same D.
- This run of the checker's program was launched by the lead session (the program itself was written in a separate session without the lead's code and is unchanged; validation in `check5tw/RESULTS.md`).
- Blocks 13..24 by complementation T(~a,~b) = T(a,b).
