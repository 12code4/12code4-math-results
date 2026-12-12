# A certified upper bound for the ice entropy of the cubic lattice

Juan Hernandez (Independent researcher with 12code4), ORCID 0009-0005-0430-0267, one@12code4.com

**Result.** Let W be the growth constant of the number of Eulerian (3-in/3-out) orientations of the cubic lattice Z^3; numerically W ≈ 2.5224 (Isaev, McKay and Zhang). Then **W ≤ 2.5442156672**. The general bound of Las Vergnas for regular graphs gives W ≤ 2.982.

By the 2-cover inequality of Csikvári and Imolay and the limit theorem of Bencs, Borbényi and Csikvári, the top eigenvalue of every layer transfer matrix T_{m,k} (m, k ≥ 3) gives W ≤ ρ(T_{m,k})^{1/(mk)}. Isaev, McKay and Zhang list these eigenvalues numerically up to the 4×5 cross-section. The note certifies ρ(T_{4,5}) by a Collatz–Wielandt bound computed with directed rounding (program A) and evaluated again in exact integer arithmetic (program D). It also gives a reflection proof for even cross-sections and the bound W ≤ 2.5523950803 from the 4×4 cross-section, checked by four independently written programs.

## Contents
- `paper/main.pdf`, `paper/main.tex`: the note (CC BY 4.0, see `paper/LICENSE`).
- `code/` (MIT licence, see `code/LICENSE`):
  - `programA/`: site-by-site sweep of the layer, per popcount sector, Tv in upward rounding (`ice_tm.c`, `ice_sec.c`); `combine.py` and `certify.py` do the exact decimal check; `results/` holds the per-sector certificates and `SUMMARY.txt` with the exact rationals for 2×2, 2×4, 2×6, 2×8, 4×4 and 4×5.
  - `programB/`: table N(d) of in-degree-prescribed layer counts built from row- and column-cycle operators, T(a,b) = N(2 − a + b), exact Collatz–Wielandt with an integer vector in 128-bit integers over all sectors (`ice_check.c`); brute-force counts of small tori (`brute.c`, `exact_small.py`); outputs `out_*.txt`; `RESULTS.md`.
  - `programC/`: N(d) for the 4×4 layer by enumerating all 2^32 layer orientations in Gray-code order (`enum.c`), power iteration and exact integer certificate (`power.c`), exact decimal check (`certify.py`), validation scripts; `data/Tv_exact.txt` is the full certificate (integer test vector w and (Tw)(a) for all 2^16 states); `RESULTS.md`.
  - `programD/`: exact evaluator of (Tv)(a) by a transfer matrix along the rows of the layer, in unsigned 128-bit integers (`tw.c`), applied to program A's 4×4 and 4×5 test vectors (`vectors44/`, `vectors45/`, doubles read as exact rationals, with SHA-256 sums); per-sector exact certificates `out44/`, `out45/` with `FINAL_all_sectors.txt`; exact maximum and ten-decimal check (`finalize.py`); independent brute force and trace checks (`brute.c`, `trace22.py`, `gf.py`, `paper_checks.py`); `RESULTS.md`.

## Reproducing the 4×5 certificate
Program A (directed rounding; the p = 10 sector has 184756 states and takes the longest):
```
gcc -O3 -march=native -fopenmp -frounding-math -fno-fast-math -ffp-contract=off -o ice_sec ice_sec.c -lm
for p in $(seq 0 10); do ./ice_sec 4 5 $p 300 > out_p$p.txt; done
python3 combine.py .
```
Program D (exact, on program A's frozen vectors):
```
gcc -O2 -march=native -fopenmp -o tw_omp tw.c -lm
for p in $(seq 0 10); do ./tw_omp cert 4 5 $p vectors45/v_p$p.bin out45/p$p; done
python3 finalize.py 20 out45/p*.cand
```

## Reproducing the 4×4 certificate
Requirements: gcc with OpenMP, Python 3 (numpy for program C's validation scripts).

Program B (about 20 s on 4 cores):
```
gcc -O3 -fopenmp -o ice_check ice_check.c -lm
./ice_check 4 4 > out_4x4.txt
python3 certify.py out_4x4.txt
```
Program C (a few minutes, about 2.5 GB RAM):
```
gcc -O3 -march=native -pthread -o enum enum.c && ./enum 4 4 data/N_4x4.bin 2
gcc -O3 -march=native -fopenmp -o power power.c -lm
OMP_NUM_THREADS=2 ./power data/N_4x4.bin data/Tv_exact.txt 200 1e-16 0
python3 certify.py
```
Program D (seconds):
```
gcc -O2 -march=native -o tw tw.c -lm
for p in 0 1 2 3 4 5 6 7 8; do ./tw cert 4 4 $p vectors44/v_p$p.bin out44/p$p; done
python3 finalize.py 16 out44/p*.cand
```
Program A:
```
gcc -O3 -march=native -fopenmp -frounding-math -fno-fast-math -ffp-contract=off -o ice_sec ice_sec.c -lm
for p in 0 1 2 3 4 5 6 7 8; do ./ice_sec 4 4 $p 300 > out_p$p.txt; done
python3 combine.py .
```

## Use of AI
This work was done jointly by the author and AI agents (Anthropic's Claude). The proofs were checked by independent AI referees and the certificate by independently written programs. The author takes responsibility for the content.
