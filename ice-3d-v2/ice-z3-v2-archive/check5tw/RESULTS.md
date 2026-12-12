# check5tw: exact verifier for twisted cross-sections Λ = ⟨(a,0),(b,c)⟩

Written 2026-12-07 by a checker agent (Claude Opus 5.5). It did not read `/home/user/work/` (the lead's code). `check4/` is unchanged.

## What changed relative to check4
The layer is C = Z²/Λ, Λ = ⟨(a,0),(b,c)⟩, 0 ≤ b < a, n = ac sites, site (i,j) ↦ bit s = i + a·j (rows of length a, j = 0..c−1). Edges: (i,j)~(i+1 mod a, j); (i,j)~(i,j+1) for j < c−1; wrap (i,c−1)~(i−b mod a, 0). b = 0 is check4's a×c torus.

- `tw.c` (copy of check4/tw.c): the only change is the closing condition of the row sweep. Wrap edge g_{i0} (1 = points +j, into (i0,0)) has lower end (i0+b mod a, c−1). So the frontier U leaving row c−1 must equal rot_b(g), U_i = g_{(i−b) mod a}, instead of U = g. Usage gains b after k: `tw cert a c b p vec out`, `tw matrix a c b p`. Output headers carry `b=`.
- `brute.c` (copy of check4/brute.c): the only change is the wrap edge in `layer_edges`. Usage `brute T|Tsector|euler a c b ...`.
- `finalize.py`: unchanged copy.
- New `euler3d.cpp`: direct count of Eulerian orientations of Z³/⟨(a,0,0),(b,c,0),(0,0,N)⟩ from the definition. Sites are canonical coset representatives; each site gets edges to s+e1, s+e2, s+e3 reduced mod the lattice (so the twist enters only through (x,c) ≡ (x−b,0)). Count by an edge-by-edge frontier DP (state = in-degree 0..3 of open vertices, u128 counts), sweeping in the order (y, z, x), i.e. across the twist and not along the transfer direction. It shares no code with tw.c or brute.c.
- New `validate.py`: tw matrix vs brute matrix, symmetry, complement, tr(T^N).

Build:
```
gcc -O2 -march=native -o tw tw.c -lm
gcc -O2 -march=native -fopenmp -o tw_omp tw.c -lm
gcc -O2 -o brute brute.c
g++ -O2 -march=native -o euler3d euler3d.cpp
```
Binaries are not kept in the repo.

## Validation (all [verified], exact, this machine)
**(a) b = 0 reproduces check4.** `tw cert 4 4 0 p vectors44/v_p<p>.bin` for p = 0..8 (vectors44 SHA256SUMS OK). After deleting the inserted ` b=0` from the header, every `.cand` file equals `check4/out44/p<p>.cand` byte for byte (`val44/`). `finalize.py 16 val44/p*.cand` gives the same max 17345830781842457959029/5345997160598510 and D = 2.5523950803. Also tw == brute for every sector of 2×2 and 4×3 with b = 0.

**(b) Full sector matrices, symmetry, complement** (`validate.py`, `logs/validate_*.log`). For every popcount sector p = 0..n, `tw matrix` == `brute Tsector` exactly, T_p is symmetric, and T_{n−p}(i,j) = T_p(C−1−i, C−1−j):

| shape (a,c,b) | n | max entry | Σ T(a,b) |
|---|---|---|---|
| (2,3,1) | 6 | 42 | 18368 |
| (3,2,1) | 6 | 38 | 17248 |
| (3,3,1) | 9 | 142 | 2093696 |
| (4,3,1) | 12 | 522 | 257614848 |
| (4,3,2) | 12 | 508 | 255683584 |
| (4,3,3) | 12 | 522 | 257614848 |
| (3,4,1) | 12 | 542 | 261524992 |
| (3,4,2) | 12 | 542 | 261524992 |
| (4,3,0) | 12 | 548 | 262005760 |
| (2,2,0) | 4 | 18 | 768 |

(b and a−b agree, as the reflection x ↦ −x predicts.)

**(c) Trace identity** tr(T^N) = Σ_p tr(T_p^N) (from tw matrices, exact Python integers; T_p² in int64 after an a-priori bound max·rowsum < 2⁶²) against `euler3d` on Z³/⟨(a,0,0),(b,c,0),(0,0,N)⟩:

| shape (a,c,b) | N | tr(T^N) from tw | euler3d count | DP time |
|---|---|---|---|---|
| (3,3,1) | 2 | 115662176 | 115662176 (also DFS `brute euler` for (3,2,1),(2,3,1), N=2) | <1 s |
| (3,3,1) | 3 | 421662244784 | 421662244784 | 0.3 s |
| (3,3,1) | 4 | 1879159755357872 | 1879159755357872 | 40 s |
| (4,3,1) | 2 | 35799643584 | 35799643584 | 0.1 s |
| (4,3,1) | 3 | 1853055317794752 | 1853055317794752 | 58 s |
| (4,3,2) | 2 | 34718272096 | 34718272096 | 0.1 s |
| (4,3,2) | 3 | 1789804564669984 | 1789804564669984 | 59 s |
| (4,3,3) | 2 | 35799643584 | 35799643584 | 0.1 s |
| (4,3,3) | 3 | 1853055317794752 | 1853055317794752 | 57 s |
| (3,4,1) | 2 | 37552099344 | 37552099344 | 0.02 s |
| (3,4,1) | 3 | 1963848759191792 | 1963848759191792 | 0.9 s |
| (3,4,1) | 4 | 134720096548021374144 | 134720096548021374144 (> 2⁶⁴) | 125 s |

euler3d itself was first checked on the untwisted 2×2×N torus (9600, 443520, 23063296, 1255940608 for N = 2..5, the check4 values), on 2×4×2 (23063296), and against the DFS `brute euler` for (a,c,b,N) = (3,2,1,2) → 370560 and (2,3,1,2) → 431168.

**(d) cert path on a twisted shape.** A random double vector (seed 7, entries in [0.5,2]) for (4,3,1), p = 6: `tw cert` + `finalize.py` gives 439244793951965746483/1909741700695800, equal to the exact max of (Tw)/w computed in Python from the brute-force matrix (`valcert/`).

Validation runtimes: 4×3 and 3×4 shapes about 4.5–6 min each (dominated by brute Tsector), 1–2 processes.
