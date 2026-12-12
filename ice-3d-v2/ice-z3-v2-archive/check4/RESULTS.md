# check4: independent exact verifier for the layer transfer matrix (4×4 test, 4×6 run)

Written 2026-12-04 by a checker agent (Claude Opus 5.5) from the definition only. It did not read `src/`, `check/`, `check3/` or the builder's code. The vector file format was taken from the task brief; the builder's `run46/FORMAT.md` (only its format section) agrees.

## Files
- `tw.c`: exact evaluator of (T w)(a) for every state a of a popcount sector. Modes `cert` (vector of doubles → exact Collatz–Wielandt candidates), `applyint` (u64 vector → exact Tw), `matrix` (full small sector matrix).
- `brute.c`: separate DFS brute force for T(a,b), for whole sector matrices, and for Eulerian orientations of m×k×N tori.
- `trace22.py`: tr(T^N) from `tw` matrices, symmetry and complement checks.
- `gf.py`: separate check of Σ_{a,b∈sector p} T(a,b) by a generating-function transfer with explicit row-edge enumeration.
- `paper_checks.py`: decimals of the paper's table, square-ice control (Remark 1).
- `finalize.py`: exact max of Tw/w over the candidate rows (Fractions), and the smallest ten-decimal D with D^{mk} ≥ max.
- `run46.sh`: the 4×6 run over sectors 0..12.
- `out44/`, `out46/`: outputs.

Build: `gcc -O2 -march=native -o tw tw.c -lm`, `gcc -O2 -fopenmp -o tw_omp tw.c -lm`, `gcc -O2 -o brute brute.c`. Binaries are not kept in the repo.

## Method
T(a,b) = Σ_J Π_rows CYC(c), where:
- J is the orientation of the mk column edges;
- c_i = 1 − a_i + b_i − L_i + U_i, with L and U the column edges below and above the row;
- CYC(c) counts orientations of the row's m-cycle with in-degree vector c. It is a 3^m table built by brute force over 2^m orientations.

The evaluation of Tw runs as follows.
1. An outer loop runs over the m wrap edges g.
2. Rows r = 0..k−1 are swept with state F_r[f][x]: x holds a on rows < r and b on rows ≥ r, and f is the frontier orientation.
3. Flux conservation gives popcount(x) = p − |g| + |f|. So each F_r[f] is stored on the colex-ranked sector of that popcount: at most 16·C(24,12) entries per stage for 4×6.
4. One row step, for each assignment "rest" of the other rows, factorizes as follows:
   - G[e] = Σ_{b−L=e} F[L][rest+b];
   - H[h] = Σ_e CYC(1+e+h) G[e];
   - F'[U][rest+a] = H[U−a].
5. Ranks come from per-row tables, so the cost is about 2^{mk−m}·k·2^m small dense operations per sector.
6. Arithmetic is unsigned __int128. Rows (rests) are parallelized with OpenMP; no two threads write the same entry. The threaded run gives a bit-identical certificate.

**Overflow.** Fix x and the orientation of every edge processed so far. Then b on the processed rows is determined, since b_s = indeg_s − 2 + a_s. So every intermediate entry, and every final (Tw)(a), is a sum of at most 2^{2mk} values w(b), one per orientation.
- w = ceil(v·2^K) with K = 79 − exponent(max v), so w < 2^79.
- Every quantity is therefore < 2^{48+79} = 2^127 for 4×6.
- The program refuses to run if 2mk + bits(max w) > 127.

**Exactness of w.** The program counts entries where v·2^K is not an integer (`inexact`) or was clamped to 1. When both counts are 0, the certificate is the exact max of (Tv)(a)/v(a) for the double vector v read as exact rationals.

**Exact max.** Rows whose long-double ratio is within relative 10⁻¹⁶ of the largest are written out with exact integers. `finalize.py` takes the exact max with Fractions.
- The long-double screening error is ≤ ~2·10⁻¹⁹ relative per ratio, so the true maximum is always among the candidates.

## Validation (all [verified], exact, on this machine)
1. **Full sector matrices of T.** `tw matrix` equals the brute-force DFS matrix (`brute Tsector`) for:
   - every sector of 2×2, 2×3, 3×2, 2×4, 4×2 and 3×3;
   - sectors 0, 1, 2 of 4×3 and 3×4.
2. **Symmetry and complement.** T is symmetric and T_{mk−p}(i,j) = T_p(n−1−i, n−1−j) (complement reverses colex order), checked for all sectors of 2×2, 2×4 and 4×2.
3. **Trace identity.**
   - tr(T_{2,2}^N) = 9600, 443520, 23063296, 1255940608 for N = 2..5. Brute-force DFS on the full torus gives Z(2,2,2), Z(2,2,3), Z(2,2,4) and Z(2,2,5) equal to these.
   - tr(T_{2,4}²) = 23063296 = Z(2,4,2) by DFS.
   - tr(T_{2,4}⁴) = tr(T_{4,2}⁴) = 75703693667456 (the value the journal gives for tr(T_{4,4}²)).
4. **4×4, sector p = 3.** The brute-force DFS matrix (560×560) times w equals `tw` exactly, for the scaled test vector and for a random 63-bit vector. Done: the full 560×560 brute matrix is also exactly symmetric.
5. **Sector sums.** Σ_{a,b} T_p(a,b) from `tw` (all-ones vector) equals `gf.py`:
   - for all 17 sectors of 4×4;
   - for sectors 0, 1, 2, 3, 22, 23, 24 of 4×6, the same code path as the big run.
6. **4×6 lattice symmetries.** T commutes with both translations and both reflections of the 4×6 layer (sector 3, random vector).
7. **Builder's 4×4 test vectors.** No entry needed rounding: inexact = 0, clamped = 0, K = 78. Exact results, against the builder's float CW_UPPER:

| p | exact max (Tv)(a)/v(a) | ≈ | float CW_UPPER | exact ≤ float, rel. gap |
|---|---|---|---|---|
| 8 | 17345830781842457959029/5345997160598510 | 3244638.981420728828 | 3244638.9814207368 | yes, 2.4e−15 |
| 7 | 100356493053179544787/33564998417658 | 2989915.024109866345 | 2989915.0241098735 | yes, 2.4e−15 |
| 3 | 1362029757667566358102/3843119092621355 | 354407.377143896628 | 354407.37714389741 | yes, 2.2e−15 |

The float bound for p = 8 (hex 0x1.8c12f7d9f31d8p+21) is exactly the paper's table entry 870976144533051/2^28. Update (2026-12-04, evening): all sectors p = 0..8 of program A's 4×4 vectors are now certified (`out44/p0..p8.cand`, `out44/FINAL_all_sectors.txt`; sectors 9..16 follow by complementation). Overall exact maximum 17345830781842457959029/5345997160598510 ≈ 3244638.98142072883, below the table entry, D = 2.5523950803. The vectors are frozen in `vectors44/` with `SHA256SUMS.txt`; a rerun from a clean build reproduces every `.cand` file byte for byte.

These sectors alone give D = 2.5523950803 (exact: D^16 ≥ max > (D − 10⁻¹⁰)^16), matching the record. The full 4×4 record rests on the earlier all-sector certificates.

## 4×6 results
Not run: the lead paused the 4×6 job and asked for the 4×4 checks only. `run46.sh` is ready; the code path was tested on 4×6 sectors 0–3 and 22–24 (items 5–6). Estimated cost: about 1–2 min per sector at 4 threads, about 1.4 GB RAM for p = 12. This is an estimate, not measured.

## Machine
Cloud VM, 4 vCPU Intel Xeon @ 2.10GHz, 15 GB RAM, gcc 13.3 `-O2 -march=native -fopenmp`. Repo commit at run time e5bcb1a2 (nothing committed by the checker). 4×4 sector runs take about 0.2 s single-threaded.

## 4×5 cross-section (2026-12-05)

Program A (directed rounding, `src/ice_sec.c`, outputs `results/sweep/r45/`) certifies sectors p = 0..10 (rest by complement), top sector p = 10, ρ(T_{4,5}) ≤ 8666791330509441/2^26 ≈ 129145254.64936258, W ≤ 2.5442156672.

Program D (`tw.c`, exact unsigned 128-bit arithmetic) reads program A's 4×5 test vectors (`vectors45/v_p0..10.bin`, frozen with `SHA256SUMS.txt`) as exact rationals w = v·2^K and evaluates max (Tw)(a)/w(a) per sector (`out45/p*.cand`). Every w is strictly positive and exactly v·2^K (no clamping, no zero rows). Overall exact maximum, from p = 10:

    rho(T_{4,5}) <= 181880333365109308129383/1408339267741012 ≈ 129145254.6493622156

below program A's float bound, and D = 2.5442156672 satisfies D^20 ≥ max > (D − 1e−10)^20 (`finalize.py 20 out45/p*.cand`, `out45/FINAL_all_sectors.txt`).

Commands:
```
gcc -O2 -march=native -fopenmp -o tw_omp tw.c -lm
for p in $(seq 0 10); do ./tw_omp cert 4 5 $p vectors45/v_p$p.bin out45/p$p; done
python3 finalize.py 20 out45/p*.cand
```
(1/20) log ρ(T_{4,5}) = 0.9338224, matching the entry 0.93382 in Table 2 of Isaev–McKay–Zhang. Programs B and C do not scale to 4×5 (B's table would need 3^20 entries; C would enumerate 2^40 layer orientations).
