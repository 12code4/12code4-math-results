# Second exact run on the committed tw46 vectors (2026-12-08)

- Session: publish-prep thread (branch claude/project-thread-rim03a), a different session from the one that regenerated the vectors.
- Vectors: `../vectors/b2_v_p*.bin`, `sha256sum -c SHA256SUMS` OK before the run.
- Program: `problems/ice-3d/check5tw/tw.c` from origin/claude/project-thread-5jlk2l, unchanged, compiled here with `gcc -O2 -march=native -fopenmp -o tw_omp tw.c -lm`; `runcert.sh 4 6 2` with 4 threads, then `finalize.py 24`.
- Machine: 4-core cloud container, 15 GB RAM. Wall time 3 min 22 s for all 13 blocks.
- Result: all 13 `.cand` files are byte-identical to `../exact/p*.cand`; overall max = 42068301088378952274179383/8093064276515156 ≈ 5198068327.5251843 (p = 12), D = 2.5399592517. [verified, exact, second run]
