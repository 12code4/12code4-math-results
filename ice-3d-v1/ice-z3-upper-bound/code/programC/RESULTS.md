# check3: third independent recheck of the 4×4 transfer-matrix bound

Written 2026-12-04 without reading `../src/`, `../check/` or the journal's program descriptions.
Repo HEAD at run time: `b3474fc` (check3 itself uncommitted). Machine: cloud VM, Intel Xeon @ 2.30 GHz,
4 vCPU shared with a background job, 2 threads used, 15 GB RAM, gcc 13.3, Python 3 + numpy 2.5.3.

## Setup
Layer = Z_4×Z_4 with an edge {x, x+e_i} for every x and i = 1,2 (32 edges; for a side of
length 2 this rule yields the required double edges). With a = vertical bits below, b = above
(1 = up), the in-layer in-degree at s must be d_s = 2 − a_s + b_s, so T(a,b) = N(d), where
N(d) = number of layer orientations with in-degree vector d ∈ {1,2,3}^16. Then
tr(T^N) = #Eulerian orientations of Z_4×Z_4×Z_N.

## Method (`enum.c`): exhaustive enumeration
All 2^32 orientations of the 32 layer edges are visited once each, in Gray-code order. The
in-degree vector sits in 3-bit fields of one 64-bit word. Flipping edge j adds ±(2^{3u} − 2^{3v}),
and because fields stay in 0..4 there is never a carry between fields. Every orientation with all
d_s ∈ {1,2,3} goes into the bin idx(d) = Σ(d_s − 1)3^s, and the result is N as 3^16 uint32 counts.
**[proved]** This is exact: Gray code is a bijection on {0,1}^32 and the arithmetic has no overflow.
The largest bin is N(2,…,2) = 2970, there are 5 033 003 nonzero bins, and 512 759 130
orientations have all d_s ∈ {1,2,3}. Then T(a,b) = N[C − B3(a) + B3(b)] with B3(a) = Σ_{a_s=1} 3^s
and C = (3^16−1)/2. T vanishes unless popcount a = popcount b, which gives 17 sector blocks.

## Validation **[verified]**
- `brute.c` is plain DFS over 3D edge orientations, with no transfer matrix. `validate_small.py`
  computes tr(T^N) with exact ints and compares it with the DFS count. All cases match:
  | layer | N | tr(T^N) = brute |
  |---|---|---|
  | 2×2 | 2, 3, 4, 5 | 9600, 443520, 23063296, 1255940608 |
  | 3×2 and 2×3 | 2, 3 | 443520, 120083840 |
  | 4×2 | 2 | 23063296 |
  | 3×3 | 2 | 120083840 |

  Counts for the same torus agree across axis permutations, for example 2×2×3 = 3×2×2 = 443520.
  T is symmetric in every case.
- 4×4 (`spot44.py`):
  - N(d) = N(4−d) holds for all 3^16 bins, so T is symmetric.
  - N is invariant under both translations and under transposition, for all bins.
  - 25 values of N(d) were recounted by a DFS on the 4×4 layer: 5 chosen d and 20 random d with
    Σd = 32. All match.
  - The 1-thread and 2-thread enumerations give identical files (sha256 `d6a03a54…`).
- Exact Tv: `certify.py` recomputed (Tv)(a) in Python ints, summing over all 2^16 b (no sector
  assumption), for 32 states. All match the C `__int128` values.

## Certified bound (`power.c`, `certify.py`)
- **Power iteration** in floating point, per sector, 201 iterations (converged to 1e−14 by about
  iteration 14). The sector spectral radii ρ_k are symmetric under k ↔ 16−k. The maximum is at k = 8:
  ρ ≈ 3244638.98142072, with ρ_7 ≈ 2989915.024. As a check, sector 0 gives 2970 and sector 1 gives
  25686.
- **Integer vector:** v(a) = max(1, round(2^61·x(a)/max_sector x)). The smallest entry ratio within
  a sector is 0.237.
- **Exact Tv:** computed in `__int128` for all 65536 states. The file is `data/Tv_exact.txt`,
  sha256 `78466e3f…`.
- **[proved]** Collatz–Wielandt bound, taken over all 2^16 states:
  ρ(T_{4,4}) ≤ R = max_a (Tv)(a)/v(a) = 17843550252718492965977 / 5499394649109770
  ≈ 3244638.98142079473. The maximum is at a = 5965 (popcount 8).
- **[proved]** Exact lower bound: ρ ≥ max_k min_a (Tv)(a)/v(a) ≈ 3244638.98142065440. The relative
  gap is 4.3e−14.
- ρ^{1/16} lies in [2.55239508024397, 2.55239508024399].
- **D = 2.5523950803.** This is the smallest 10-decimal number with D^16 ≥ R, checked exactly with
  Fractions (and (D − 1e−10)^16 < R). It agrees with the claimed W ≤ 2.5523950803 (no tuning toward
  the claim; the rounding up from 2.55239508024 is all that separates them).

## Runtimes
| step | time |
|---|---|
| enum 4×4 | 3.2 s (2 threads); 6.2 s (1 thread) |
| small validation | about 65 s, mostly the 2×2×5 DFS |
| spot44 | about 1 min |
| power | 72 s total (build 3 s, 201 iterations 68 s, exact Tv 0.2 s; about 2.4 GB of uint16 blocks) |
| certify | 0.7 s |

Reproduce with:
`gcc -O3 -march=native -pthread -o enum enum.c; ./enum 4 4 data/N_4x4.bin 2; gcc -O3 -march=native -fopenmp -o power power.c -lm; OMP_NUM_THREADS=2 ./power data/N_4x4.bin data/Tv_exact.txt 200 1e-16 0; python3 certify.py`

`data/*.bin` is git-ignored. The 172 MB N_4x4.bin regenerates in about 3 s.
