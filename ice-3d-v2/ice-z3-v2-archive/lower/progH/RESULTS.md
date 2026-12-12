# Independent checker: layer transfer matrices for the 3D ice rule

Written from the definitions only (no other implementation was read). Machine: 4-core cloud VM, runs with OMP_NUM_THREADS=1 or 2 (stated per row). Date 2026-12-07.

## Files and build
- `ice.cpp` — sweep transfer matrix (double + exact `unsigned __int128`), power iteration, exact Collatz–Wielandt.
  `g++ -O3 -march=native -fopenmp -o ice ice.cpp`
- `brute3d.c` — direct backtracking count of ice-rule orientations of a 3D slab graph (dangling half-edges free).
  `gcc -O2 -o brute3d brute3d.c`
- `validate.py` — validation suite (`OMP_NUM_THREADS=2 python3 validate.py`, output in `validate.log`).
- `finalize.py` — reduces the exact fractions and prints safely rounded decimals (`python3 finalize.py out/*.txt`).
- Runs: `OMP_NUM_THREADS=2 ./ice solve TYPE P Q 60 2e-15 300 > out/X.txt`; Tper: `./ice power T m k ITERS`. Raw outputs in `out/`.

## Method
- State index: site s=(x,y) -> bit x+W*y. Vector indexed by (config bits, frontier bits). The frontier holds the W vertical in-plane edges cut by the sweep, the current horizontal edge, and (x periodic) the x-wrap edge of the current row. Processing site k replaces config bit b_k by a_k in place, summing over the orientations of the site's edges; dangling half-edges contribute binomial multiplicities; the local in-plane in-degree must equal 2 - a_k + b_k. y-periodic wrap edges (W of them) are fixed externally and summed over (2^W sweeps).
- Cost per T·v: (number of external choices) × n × 2^(n+f), f = W+1 (+1 if x periodic). For A(P,Q) the sweep uses W = min(P,Q) (A(P,Q) ≅ A(Q,P), verified below).
- Power iteration in double from v = 1 until the floating CW ratio spread is < 2e-15 (or max iterations). Then v_int(a) = max(1, round(v(a)·2^60/max v)) (uint64), T·v_int evaluated exactly in `unsigned __int128`, L = min (Tv)(a)/v(a), U = max, located with exact 256-bit cross-multiplication. Guards: the exact T·v_int is compared with a double evaluation of the same vector (max rel. diff ≤ 5e-16 in every run, so no overflow), and bit sizes are checked (|Tv| ≤ 2^126, v < 2^63).
- Rigour: Collatz–Wielandt min_a (Tv)(a)/v(a) ≤ rho ≤ max_a (Tv)(a)/v(a) holds for any nonnegative matrix and positive v; v_int ≥ 1 everywhere. Decimals: L rounded down, U rounded up.

## Validation
1. Dense T from the sweep equals dense T from direct enumeration of all in-plane orientations of a layer (numpy, independent code) for A(1,2), A(1,3), A(2,2), A(2,3), A(3,2), A(3,3), B(2,2), B(2,3), B(2,4), Tper(2,2), Tper(2,3), Tper(3,2). All symmetric.
2. tr(T^N) (from sweep T) vs direct 3D backtracking count of the P×Q×N slab, periodic z (cases with count ≤ 2e8):

| matrix | N | tr(T^N) | brute3d |
|---|---|---|---|
| A(1,2) | 2 | 2720 | 2720 |
| A(1,2) | 3 | 127872 | 127872 |
| A(1,3) | 2 | 71168 | 71168 |
| A(1,3) | 3 | 16229376 | 16229376 |
| A(2,2) | 2 | 473088 | 473088 |
| A(2,3) | 2 | 82547712 | 82547712 |
| A(3,2) | 2 | 82547712 | 82547712 |
| B(2,2) | 2 | 39744 | 39744 |
| B(2,2) | 3 | 5826752 | 5826752 |
| B(2,3) | 2 | 5826752 | 5826752 |
| Tper(2,2) | 2 | 9600 | 9600 |
| Tper(2,2) | 3 | 443520 | 443520 |
| Tper(2,3) | 2 | 443520 | 443520 |
| Tper(3,2) | 2 | 443520 | 443520 |

(Larger N was skipped as too slow for plain backtracking: A(2,2) N=3 = 262005760, A(3,3) N=2 = 96557127680, etc. Note B(2,2),N=3 = B(2,3),N=2 and Tper(2,2),N=3 = Tper(2,3),N=2, as the 3D slabs coincide.)
3. A(P,Q) equals A(Q,P) after relabeling (x,y)->(y,x): checked entrywise for (2,3), (2,4), (3,4). Also A(5,2), A(4,3), A(2,4) were rerun with the untransposed sweep (W=P); exact bounds agree (out/alt_*.txt).
4. Tper (float power iteration, Rayleigh quotient): rho(Tper(2,2)) = 60.9136645896019, rho(Tper(2,4)) = 2401.33164510969 (also Tper(4,2)), rho(Tper(4,4)) = 3244638.9814205 (240 iterations; convergence is slow here, the value is stable from iteration 190 on). All match the stated values.

## Results (exact Collatz–Wielandt bounds, K = 60)
| matrix | states | L (exact) | U (exact) | L (15 sig, down) | U (15 sig, up) | (U-L)/L |
|---|---|---|---|---|---|---|
| A(4,4) | 2^16 | 30101499755183913191483569/46801113060284848 | 26309314056904616708946811/40905110766239640 | 643179142.265483 | 643179142.265484 | 8.3e-16 |
| A(4,2) | 2^8 | 825449524096538475562/8229385555078029 | 1582449052202646679387/15776353358609902 | 100305.122244173 | 100305.122244174 | 6.5e-16 |
| B(2,4) | 2^8 | 186200795523837144164/7307107522396371 | 783254174362519148119/30737368513014908 | 25482.1480254847 | 25482.1480254848 | 5.9e-16 |
| B(2,6) | 2^12 | 2585064319441738832734/642663574043503 | 74703566577313640898103/18571785904631200 | 4022422.34327528 | 4022422.34327530 | 6.3e-16 |
| B(2,8) | 2^16 | 12394431993568837650778523/19397942579033168 | 49880738681965008135665833/78065998123558240 | 638956010.054680 | 638956010.054682 | 7.4e-16 |
| B(2,10) | 2^20 | 2952631510738711326543804401/29069505325011064 | 2592741767721056281085680069/25526287431745664 | 101571439820.763 | 101571439820.764 | 8.7e-16 |
| A(4,5) | 2^20 | 840235694507489596595987443/16306291225441820 | 15823868984432445318405192627/307090757581581760 | 51528314004.1382 | 51528314004.1383 | 1.0e-15 |
| A(5,2) | 2^10 | 2366091910645285170131/1870825227621055 | 16147277236794432232993/12767354250303666 | 1264731.66798911 | 1264731.66798912 | 6.7e-16 |
| A(4,3) | 2^12 | 38417161595695150847719/4784488667371482 | 437294249440804155578885/54460800690457296 | 8029522.95773769 | 8029522.95773771 | 7.3e-16 |
| B(2,12) | 2^24 | 956424468415918669845545290807/59228999465729936 | 2337433246959135684551093697601/144751454095083936 | 16147908575921.6 | 16147908575921.7 | 9.4e-16 |

20 significant digits (L down, U up):

- A(4,4): L >= 643179142.26548322394, U <= 643179142.26548375702
- A(4,2): L >= 100305.12224417364379, U <= 100305.12224417370868
- B(2,4): L >= 25482.148025484708293, U <= 25482.148025484723454
- B(2,6): L >= 4022422.3432752879090, U <= 4022422.3432752904255
- B(2,8): L >= 638956010.05468079738, U <= 638956010.05468127233
- B(2,10): L >= 101571439820.76301603, U <= 101571439820.76310403
- A(4,5): L >= 51528314004.138200769, U <= 51528314004.138254706
- A(5,2): L >= 1264731.6679891110128, U <= 1264731.6679891118575
- A(4,3): L >= 8029522.9577376962361, U <= 8029522.9577377020905
- B(2,12): L >= 16147908575921.640044, U <= 16147908575921.655192

Runtimes (power iteration + exact pass):

| matrix | threads | iterations | power (s) | exact T·v (s) | min v/max v |
|---|---|---|---|---|---|
| A(4,4) | 1 | 25 | 2.20 | 0.22 | 0.0273051 |
| A(4,2) | 1 | 17 | 0.00 | 0.00 | 0.332635 |
| B(2,4) | 1 | 20 | 0.00 | 0.00 | 0.202813 |
| B(2,6) | 1 | 21 | 0.11 | 0.01 | 0.0891875 |
| B(2,8) | 1 | 21 | 2.24 | 0.18 | 0.0396579 |
| B(2,10) | 1 | 21 | 48.04 | 5.28 | 0.01768 |
| A(4,5) | 2 | 25 | 34.30 | 2.37 | 0.00627003 |
| A(5,2) | 1 | 18 | 0.01 | 0.00 | 0.224467 |
| A(4,3) | 1 | 21 | 0.06 | 0.01 | 0.105457 |
| B(2,12) | 2 | 22 | 576.84 | 52.11 | 0.00788657 |

Wall clock of the whole job ≈ 30 min (B(2,12): 11 min, Tper(4,4) validation: 7 min, validation suite ≈ 4 min).
Peak memory (estimated from allocations, not measured): B(2,12) about 2.7 GB, dominated by the 2^27-entry u128 sweep buffer (2 GB).

All ten matrices are bracketed to relative width ≤ 1.05e-15; the remaining gap is the double-precision accuracy of the power-iteration vector, not the exact arithmetic.
