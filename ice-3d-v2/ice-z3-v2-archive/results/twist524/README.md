# Twisted cross-section Λ = ⟨(5,0),(2,4)⟩ (a=5, b=2, c=4, n=20): W ≤ 2.5426635464

- Program A' (`src/ice_tw.c` = `src/ice_sec.c` plus the twist at the seam; lead): power iteration per popcount sector, certified Collatz–Wielandt pass with FE_UPWARD. Build: `gcc -O3 -march=native -fopenmp -frounding-math -fno-fast-math -ffp-contract=off -o ice_tw src/ice_tw.c -lm`; run `TWIST=2 ./ice_tw 5 4 p ITERS vecfile [gaptol [target]]`. Outputs `cert_p*.out`, logs `cert_p*.err`, driver log `drive_lower.log`. Top sector p = 10: CW_UPPER = 0x1.e6ac817ad4a02p+26 = 4280828462277889/33554432 ≈ 127578629.91922763; CW lower ≈ 127578629.9175. Sectors 0..9 all below 1.2e8.
- Program check5tw (`check5tw/`, checker, written without reading the lead's code, validated in `check5tw/RESULTS.md`): exact __int128 evaluation of T w for the same vectors read as exact rationals. `FINAL_all_sectors.txt`: max over sectors 0..10 = 725573321055496402653113/5687263780108568 ≈ 127578629.91922725 (p = 10), D = 2.5426635464.
- Sectors 11..20 follow by complementation T(~a,~b) = T(a,b).
- Vectors: `vectors/v_p{0..10}.bin` (doubles, colex order over the popcount sector, site s = i + 5 j), `vectors/SHA256SUMS`.
- Machine: cloud VM, 4 cores, 15 GB. Top sector about 55 s per iteration on 4 threads (10 iterations), lower sectors 1–2 iterations each; exact check about 12 s for the top sector.
- Scan of other shapes (6 iterations, `scan_n20_n21.txt`): 4×5 b=0,1,2: 2.54422, 2.54410, 2.54402; 5×4 b=1: 2.54345; 3×7 b=0,1: 2.5511.
