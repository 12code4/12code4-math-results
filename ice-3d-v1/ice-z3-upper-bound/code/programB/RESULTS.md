# Independent check: W <= rho(T_{m,k})^(1/mk)

Checker written independently of `src/ice_tm.c` (not read). Machine: cloud VM, 4 cores, 15 GB RAM, gcc 13.3 -O3 -fopenmp. Repo HEAD at run time: 8d8e1ff (checker code uncommitted). Date 2026-12-04.

## Method
- Layer table N(d), d in {1,2,3}^{mk}: number of orientations of the m x k layer torus (double edges when a side is 2) with in-degree d. Built as (product of row-cycle operators) applied to the product tensor of column-cycle counts; no site sweep, no seam. For n = mk <= 8 the table equals a brute-force enumeration of all 2^{2n} layer orientations (`exact_small.py`).
- T(a,b) = N(2 - a + b) = N[c0 - A3(a) + A3(b)], A3(x) = sum x_s 3^s, c0 = (3^n-1)/2. Block-diagonal by popcount (handshake: N(d)=0 unless sum d = 2n, checked).
- Per popcount sector: double power iteration, then exact Collatz-Wielandt with an integer vector v (max entry 2^40) and exact int128 Tv. Upper bound = max over ALL a in ALL sectors of (Tv)(a)/v(a); lower bound = min over the top sector.
- `certify.py`: smallest decimal D (10 places) with D^n >= upper bound, exact `Fraction` arithmetic.

## Results [verified, exact CW arithmetic]
| size | n | rho(T) (enclosure) | certified W <= | runtime |
|---|---|---|---|---|
| 2x2 | 4 | 60.91366458960 (+-1.4e-11) | 2.7936930148 | 0.01 s |
| 2x4 | 8 | 2401.331645110 (+-1.3e-9) | 2.6457969899 | 0.4 s |
| 2x6 | 12 | 105338.1323265 (+-1.5e-7) | 2.6214935963 | 1.0 s |
| 2x8 | 16 | 4727353.16331 (+-4e-5) | 2.6131457171 | 35.8 s |
| 4x4 | 16 | 3244638.981422 (+-4e-6) | **2.5523950803** | 20.7 s |
| 4x6 | 24 | not done: table has 3^24 = 2.8e11 entries | - | - |

Exact upper bounds on rho (reduced fractions):
- 2x2: 58458813730814/959699504613
- 2x4: 465062660910212/193668651249
- 2x6: 19554344802336690/185634056447
- 2x8: 269019414774187793/56906984835
- 4x4: 65058752292663774/20051152891

In every size the top sector is the middle one (popcount n/2); the bound covers all sectors.

## Sanity checks [verified]
- T symmetric, and T(a,b)=T(~b,~a)=T(~a,~b) separately (exact, 2x2 and 2x4); N(e)=N(2-e) for all table entries (all sizes) => T symmetric.
- Brute-force backtracking on the multigraph (`brute.c`): Z(2,2,2)=9600, Z(2,2,3)=443520, Z(2,2,4)=Z(2,4,2)=Z(4,2,2)=23063296, Z(2,3,2)=Z(3,2,2)=443520, Z(2,2,5)=1255940608. All equal tr(T_{2,2}^N) / tr(T_{2,4}^2).
- Axis-permutation cross-checks between tables: tr(T_{2,6}^2)=tr(T_{2,2}^6)=70121226240; tr(T_{2,8}^2)=tr(T_{2,2}^8)=229668116320256; tr(T_{4,4}^2)=tr(T_{2,4}^4)=75703693667456.
- Agrees with the main program's rho(T_{2,2}) = 60.9136645896019 and W <= 2.79369302.

## Files
`ice_check.c` (table + CW), `certify.py`, `exact_small.py`, `brute.c`, `out_*.txt` (raw output), `N22.txt`, `N24.txt` (tables), `brute_225.txt`, `times_big.txt`.

## Referee note on the argument
Correct as stated. Symmetry: the two maps give T(a,b)=T(~b,~a) and T(a,b)=T(~a,~b); composing them gives T=T^T [proved; also checked exactly]. Trace steps: for symmetric nonnegative X and even m, tr X^m = sum lambda^m >= rho^m. For any L, tr X^L <= 2^{kN} rho^L. Evenness is needed only for m and k; L, M, N are arbitrary. Multigraph sides of length 2: the trace and transfer identities hold with the two parallel edges as distinct edges, and the reflection permutes them [proved; brute force confirms Z(4,2,2)=Z(2,2,4) etc.]. Limits: the chain gives (1/mkN) log Z(m,k,N) >= (1/N^3) log Z(N,N,N) - 2 log2/N for every N. Take L=M=N, so the limit is along the diagonal only. The left side is <= (log 2^{mk} + N log rho)/(mkN), so its limsup is <= log rho/(mk). The only external input is existence of lim Z(N,N,N)^{1/N^3} = W [literature: arXiv 2409.18012, hypotheses not re-checked here]. If W is defined as the torus limit, only the diagonal subsequence is needed.
