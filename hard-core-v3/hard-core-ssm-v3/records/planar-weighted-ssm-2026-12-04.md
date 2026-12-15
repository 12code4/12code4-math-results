# Hard-core SSM on honeycomb and triangular lattices: pruned tree + degree-weighted criterion (2026-12-04)

Machine: cloud container, 4 cores, 15 GB. Code (this commit; parent 65f134ef): `src/pt_lattice_w.c` (saw-connective's pt_lattice.c +
KILL_RANK kills + DUMP), `src/w_check.c` (weighted criterion on a dump: WSCAN float search, WCERT exact check),
`src/pt_auto_w.c` (pt_auto.c + DUMP, plain SAW, Z^d and tri), `src/ssm/xi_bounds.py`, `src/ssm/sym_check.py` (now any number of families).
Build: `gcc -O2 -fopenmp -o X X.c -lm`.

## Kill rule for planar lattices
At v_i (entered from v_{i-1}) the other edges get positions 1..deg-1 counter-clockwise from the back edge (rotation system of
the embedding in saw-connective/src/lattices); rank(pos) = KILL_RANK[pos-1]. New vertex u adjacent to v_i (1 <= i <= n-2) is
killed iff rank_i(v_{i+1}) < rank_i(u). v_0 never kills; kills needing forgotten vertices are skipped (superset).
Validation [verified]: on `sq`, KILL_RANK=021 and 120 reproduce pt_kill.c's Z² rule 201 exactly (a_n to n = 12, certified
2.4541886290 at K = 16; more states since only translations are lumped). Honeycomb (K = 16, 24) and triangular (K = 13)
automaton counts equal brute-force free-walk counts with the same rule for n <= 14 resp. 11.

## Plain SAW + weighting (no kills) [heuristic, float]
| lattice | K | λ* (best q) | best known |
|---|---|---|---|
| Z³ | 16 | 0.8246 (q 1.81) | 0.822 SSŠY; 0.8262 from the lab's μ(Z³) ≤ 4.72341 |
| triangular | 14 | 0.963 (q 1.8) | 1 (uniqueness; SSM by Wang–Yin–Zhong) |
| honeycomb | 24 | 4.82 (q 1.45) | 4.976 (SSŠY, exact μ) |
No gain over the best known: the kills are needed.

## With kills
Triangular: all 120 rank strings at K = 10; best 01432/23410 (3.3611) and 03421/12430 (3.3614); at K = 13 03421 gives 3.3171824.
Honeycomb: 01 and 10 are mirror images (identical numbers).
| lattice | rank | K | states | certified growth ≤ | λ_c(growth) | float weighted λ* (q) |
|---|---|---|---|---|---|---|
| honeycomb | 01 | 24 | 470,072 | 1.8398358971 | 5.0399 | 5.0803 (1.5) |
| honeycomb | 01 | 30 | 11,915,750 | – | – | 5.1480 (1.44), 5.1358 (1.47), 5.1238 (1.50) |
| triangular | 03421 | 13 | 431,257 | 3.3171823554 | 1.4187 | – |
| triangular | 03421 | 16 | 9,070,213 | – | – | 1.4403 (1.7), 1.4374 (1.8) |
| triangular | 03421 | 18 | 72,575,575 | built, dump not evaluated | | |

## Exact certificates [verified: rigorous per-node bounds + exact integer check on every state]
| lattice | K | λ | q | P_1, P_2, P_3.. (/2^40) | max ratio | result | wall |
|---|---|---|---|---|---|---|---|
| honeycomb | 30 | 51/10 = 5.1 | 147/100 | 584807759327, 599258926440 (P_3 = P_2, root only) | 0.9981255 | PASS | 32 s |
| triangular | 16 | 143/100 = 1.43 | 17/10 | 301689725794, 328715385657, 333203209822 (P_3..P_6) | 0.9962748 | PASS | 23 s |
Per-node bounds: ξ(1..d) from xi_bounds.py; P_d for d >= 2 inflated by 5e-4 relative and checked against the non-symmetric
families with sym_check.py (honeycomb j = 1, 12 s; triangular j = 1..4, 33 s; all PASS, best values = equal patterns).
Degree > max non-root degree occurs only at the roots (empty states, never re-entered).

## What these prove (if the theory transfers)
SSM for the hard-core model for λ ≤ 5.1 on the honeycomb lattice (published 4.976, SSŠY 2017) and λ ≤ 1.43 on the triangular
lattice (published: uniqueness for λ < 1 by disagreement percolation, SSM at λ = 1 by Wang–Yin–Zhong). Conditions:
1. notes/free-tree-proof.md (history-dependent Weitz identity, Theorem 2, Lemma 2.1′) is written for Z²; the arguments use only
   bounded degree, a translation-invariant local rule and the tree recursion, so they should transfer [sketch, not written out].
2. Automaton soundness (Lemma U + "a detected kill is a true kill") for pt_lattice_w.c [sketch; validated against brute force].
3. Not yet rechecked by an independent program (an independent checker was started and stopped early; see
   indep-planar-kill-2026-12-04.md if present).
Unrefereed.

## Larger λ, 2026-12-04 afternoon [verified: same pipeline; the independent program certifies the same parameters, results/indep-planar-weighted-2026-12-04.md]
Machine: cloud container, 4 cores, 15 GB. Repo HEAD b261185d. P_d from `xi_bounds.py` (ξ upper bounds); P_d for d ≥ 2 = ⌈max ξ upper · (1 + 2·10⁻⁵) · 2⁴⁰⌉, checked against all non-symmetric families with `sym_check.py`.
| lattice | K | λ | q | P_1, P_2, P_3.. (/2^40) | sym_check | max ratio | result | wall |
|---|---|---|---|---|---|---|---|---|
| honeycomb | 30 | 1031/200 = 5.155 | 14201/10000 | 599317316963, 599329303310 (P_3 = P_2, root only) | j = 1 PASS (861,244 boxes, 2 min) | 0.999941638 | PASS | 24 s |
| triangular | 16 | 1443/1000 = 1.443 | 4297/2500 | 298891356677, 328418935448, 334489580206 (P_3..P_6) | j = 1..4 PASS (5.9M boxes, 14 min) | 0.999598885 | PASS | 15 s |
Best points found in every family are the equal patterns ξ(k). Independent program: 0.999952889 and 0.999608693, PASS; control honeycomb 5.16 FAIL.
