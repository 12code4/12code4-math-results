# Referee 4: kagome lattice, SSM to λ = 78/25 = 3.12 (K = 24, rule 021, q = 8/5)

Date 2026-12-05. Fresh adversarial referee (Claude, subagent). Claim under review: journal Entry 10 and
`results/kagome-k24-2026-12-05.md`. Method: `paper/draft.tex` (Thm 2.3, Lemma 2.5, Lemma 3.2, Thm 4.1,
Lemma 5.2, Cor 5.3, Lemma 5.4, §6). Data: `problems/saw/src/lattices/kagome36.lat`, rank string 021, K = 24,
q = 8/5, P = 463731042915, 495685573664, 495937387911 (, 495937387911 for the root row).

I did not read `src/ssm/*.py` or `src/indep/arch/psi_arch.py`. All work ran in the scratch directory
`<scratch>` (cloud VM, 4 cores, 15 GB, gcc 13.3, Python 3.13.18, mpmath 1.3.0). The machine restarted once
during the review. The 4-dimensional full-cube run was lost and was restarted; everything else had either
survived or was rerun. No file under `src/`, `paper/` or `results/` was changed.

## Verdict: ACCEPT, with MINOR FIXES to the write-up only

I found no mathematical gap. The kagome lattice with `kagome36.lat` and rule 021 meets every hypothesis that the
general part of the paper (§§2–5) uses. The per-node factors are correct, and both the claimed P and my own,
sharper P certify. The control at 25/8 fails, as it should. The fixes below are about the write-up only: the
paper's §6 does not yet describe the kagome case.

## 1. Hypotheses (structural check)

What the argument actually uses. Thm 4.1 + Cor 5.3 + Lemma 5.4 are stated for an arbitrary connected
bounded-degree graph and an arbitrary rule (Remark 1 in §8: planarity is used only to *define* rules). So the
kagome claim does **not** depend on §6 being "about" kagome. It needs only the following:
(i) a legitimate order rule, i.e. a total order on N(v_i) for each walk with i ≥ 1;
(ii) a suffix automaton that meets Lemma 5.4's hypotheses for that rule, with a root for every vertex class;
(iii) P_d ≥ α(d) for every degree d of a non-root state.

- **Lattice and embedding** [verified: exact integer/float geometry, `referee4-kagome-geo.py`]. I built the kagome
  lattice independently: triangular-lattice points a(1,0) + b(1/2, √3/2) with (a,b) not both even, and edges
  at Euclidean distance 1. The edge set, the 3 classes (period 2) and the counter-clockwise cyclic order at
  every class all agree with `kagome36.lat`. The file's raw coordinates map to the true geometry by
  (x,y) ↦ (x + y/2, √3y/2), which is linear with positive determinant, so atan2 order on the raw vectors
  is the true ccw order. Face tracing with this rotation system on the 4×4, 6×6 and 10×10 tori gives
  V − E + F = 0, with 2 triangles and 1 hexagon per 3 vertices (3.6.3.6). So it is a cellular torus
  embedding, and its lift is the standard planar kagome embedding. Degree 4 holds at every class.
- **Rule 021 is a legitimate order rule** [proved]. In kagome every vertex's 4 edges are two collinear pairs,
  so position 2 is always "straight". Positions 1 and 3 are the right and left turns (one by 60°, one by 120°,
  depending on the side of the incoming triangle). Ranks (0,2,1) form a permutation, so π_w (decreasing rank)
  is a total order that depends only on (v_{i−1}, v_i). That is "straight > left > right". Any total order
  is admissible for Thm 2.3. Even a wrong orientation convention (cw instead of ccw) would only give the mirror
  rule 120, which is again a rule and, by the kagome reflection, has the same counts. **Correctness therefore
  does not depend on the orientation convention.**
- **Root** [proved]. T⁺(v) ignores kills at index 0. In `arch_free` the automaton's kill loop runs over
  t = 1..L−1 and the brute force over 1 ≤ i ≤ n−1, so no stored u_0 is ever a killer. A stored u_t with t ≥ 1
  has walk index ≥ 1, so no kill at index 0 is ever applied (Remark 2.4: dropped kills only enlarge the tree).
  There are 3 root states, one per class (ids 0,1,2). `edge-into-root = 0`. The 3 roots are the only
  degree-4 states (deg-hist `2979504 6624018 18778542 9578400 3`). Cor 5.3 needs only α(4) < ∞ at the
  roots, so P_4 is not needed by `arch_free`. It is still a valid bound (see §2).
- **Lumping by translations only** [proved]. The key is (class of u_0, first edge, relative positions). Two
  equal keys are translates by the (2Z)² period. The rule, `dist` and the trimming are translation invariant
  (rotation is per class). The trimming depends only on the stored suffix. Lemma 5.4's hypotheses
  (memory ≥ 2, rule invariant under the lumping group, order determined by v_{i−1}, v_i and the class) hold.
  The table distance is exact whenever it is ≤ K, because a path of length ≤ K stays inside the BFS box, so
  the trimming test against K is exact.
- Integer bounds in `wcert` [verified by reading]: x < 2^58, at most 3 children, P < 2^43, so
  P·Σx·2^20 < 2^123 fits u128.

## 2. Per-node factors (my own code, `notes/referee4-kagome-node.py`)

For q = 8/5: a = 8/3, p = 4/3, q/2 = 4/5, q/a = 3/5. Substituting t_i = u_i³ gives
Ψ_d⁵ = Φ_d(u) = G(F)⁴(Σu_i⁴)³ with F = λ∏(1 − u_i³). This is a **rational function on the closed cube [0,1]^d**,
smooth up to the boundary, so the singular derivatives of t^{4/3} and B^{3/5} disappear. α(d) ≤ T ⇔
max Φ_d ≤ T⁵. The rigorous branch and bound uses interval arithmetic on doubles with every +,−,*,/ rounded
outward by one ulp (only these four operations occur), and exact-Fraction constants. Bounds are the minimum of:
the natural extension, the monotone bound, and the mean-value form with an interval forward-mode gradient.

- **α(1) in closed form** [proved]. max_t t·G(λ(1−t)) is attained at t* = s/(s+1), s = √(1+λ), with
  value (s−1)/(s+1). So α(1) = ((s−1)/(s+1))^{q/2} = ξ(1), and 2^40 α(1) = 463731009115.852 at λ = 78/25.
  It is checked rigorously with mpmath intervals at 200 bits (and by branch and bound).
- **Values** [verified: mpmath, 50 digits; the maxima are rigorous bounds below]: 2^40 ξ(k) = 463731009115.85,
  495675609701.89, 495927404198.44, 489269745428.60, 480996451583.74 for k = 1..5. So α(2) = ξ(2), and
  α(3) = α(4) = ξ(3) (ξ(4) < ξ(3), as claimed).

| d | claimed P_d | 2^40 α(d) | claimed slack | full-cube check, claimed P | my P (sharp) | full-cube check, my P | P that fails [proved: point value] |
|---|---|---|---|---|---|---|---|
| 1 | 463731042915 | 463731009115.85 | +7.3·10⁻⁸ | PASS (closed form + BnB) | 463731009116 | PASS | 463731009115 |
| 2 | 495685573664 | 495675609701.89 | +2.01·10⁻⁵ | PASS, 1835 boxes | 495675610198 (+1·10⁻⁹) | PASS, 3711 boxes | 495675609701 |
| 3 | 495937387911 | 495927404198.44 | +2.01·10⁻⁵ | PASS, 67211 boxes | 495927453792 (+1·10⁻⁷) | PASS, 94435 boxes | 495927404198 |
| 4 (root) | 495937387911 | 495927404198.44 | +2.01·10⁻⁵ | PASS, 1,697,953 boxes | 495927453792 | via families | 495927404198 |

- d = 1, 2, 3: **[verified: full-cube interval branch and bound on [0,1]^d (sorted region by permutation
  symmetry), outward-rounded double intervals; no use of Lemma 3.2]**. The d = 2 cube *is* the j = 1 family.
- Two-value families of Lemma 3.2 **[verified: interval branch and bound on [0,1]², same code with
  multiplicities]**: sup Ψ^{(1)}, Ψ^{(2)} and Ψ^{(3)} are all ≤ my P_3 = 495927453792 (and ≤ the claimed
  495937387911). Ψ^{(1)} ≤ 495675610198 as well. Together with Lemma 3.2 this gives α(4) ≤ P_3 for my P and
  for the claimed P_4. I reread the proof of Lemma 3.2: g''(s) = p y^{p−2}(1−y)((p−1)−py) is correct, the
  Lagrange and second-order steps are sound, and so is the bookkeeping j ≤ d−1 [proved, by hand].
- d = 4 full cube without Lemma 3.2, claimed P_4 = 495937387911: **PASS**, 1,697,953 boxes, 379 s.
  The best point is (0.7189, 0.7190, 0.7190, 0.0002), i.e. the 3-equal pattern with one coordinate 0
  [verified: full-cube interval branch and bound on [0,1]⁴]. So the root-row factor holds independently of
  Lemma 3.2 as well. (This run is the one lost in the restart; it was rerun.)
- Sharpness: every P in the "fails" column is shown too small by a rigorous interval evaluation of Φ_d at
  the equal pattern. So my d = 1 bound is sharp to one unit of 2^−40, and my d = 2, 3 bounds are sharp to
  1·10⁻⁹ and 1·10⁻⁷ relative.

Remark for the paper: the closed form for ξ(1) makes P_1 an exact algebraic quantity, so no branch and bound
is needed for d = 1.

## 3. Exact certificate with `arch_free` (K = 24, 37,960,467 states, 72,916,314 transitions)

Build: `gcc -O2 -fopenmp -o arch_free arch_free.c -lm` (copy of `src/indep/arch/arch_free.c`,
sha256 ea3570a2…e881, unchanged). Each run takes 2.1–2.6 min wall time, 2.9 GB, `OMP_NUM_THREADS=3`.

| run | P_1, P_2, P_3 | result |
|---|---|---|
| λ = 78/25, claimed P | 463731042915, 495685573664, 495937387911 | **PASS**, 0 failures over 37,960,464 non-root states; max ratio 0.999828427; weighted Perron 0.999828426 [verified: u128 exact] |
| λ = 78/25, my P | 463731009116, 495675610198, 495927453792 | **PASS**, 0 failures; max ratio 0.999808936; weighted Perron 0.999808935 [verified: u128 exact] |
| control λ = 25/8 | 464023680667, 496019909935, 496285532472 (= ⌈2^40 ξ⌉ at 25/8) | **FAIL** (exit 2), 32,210,616 failures; weighted Perron 1.000515454 > 1, so no positive x exists for this automaton [heuristic: float Perron] |
| replay `autom … 24 16` | — | for each of the 3 classes the automaton counts equal the brute-force free-walk counts for n ≤ 16; 2,392,308 free nodes per class; 0 rejected, 0 state mismatches, 0 degree violations; unweighted Perron 2.221586576 [heuristic: float] |

These numbers match the claim's table: 0.999828469 (`w_check`, root row included) and 0.999809001 (`arch_free`,
uninflated production P). The control's 1.000516 also matches. The certificate's margin is 1 − 0.99983 ≈ 1.7·10⁻⁴,
far above the required 2^−20.

Commands:
```
OMP_NUM_THREADS=3 ./arch_free wcert ./kagome36.lat 021 24 463731042915 495685573664 495937387911
OMP_NUM_THREADS=3 ./arch_free wcert ./kagome36.lat 021 24 463731009116 495675610198 495927453792
OMP_NUM_THREADS=3 ./arch_free wcert ./kagome36.lat 021 24 464023680667 496019909935 496285532472
OMP_NUM_THREADS=3 ./arch_free autom ./kagome36.lat 021 24 16
./arch_free brute ./kagome36.lat <rs> 16|12
python3 referee4-kagome-node.py 78 25 {xi|cert D P|fam j P|lower D P};  python3 referee4-kagome-node.py 25 8 xi
python3 referee4-kagome-geo.py kagome36.lat 16 021
```

## 4. arch_free's rule against §6, word for word [verified: reading + independent brute force]

- "list the other edges at v_i counter-clockwise starting after the back edge … position 1, …, deg−1":
  `posof(c,b,e) = RPOS[e] − RPOS[b] mod deg`, with RPOS the ccw (increasing atan2) rank. ✓
- "A rank string assigns a rank to each position": `RANK[p] = RS[p−1]`. ✓
- "dies at v_j if some v_i with 1 ≤ i ≤ j−2 is adjacent to v_j and the rank at v_i of the exit v_{i+1} is
  smaller than the rank of v_j": `step` uses t = 1..L−1 (j = L+1), and `brec` uses 1 ≤ i ≤ n−1 (j = n+1), with
  `rk(exit) < rk(v_j)`. ✓ This agrees with (c) in Def. 2.2 under "π orders by decreasing rank". No kills at i = 0. ✓
- Independent check: my own Python enumerator (`referee4-kagome-geo.py`), using my own kagome geometry and
  my reading of §6, reproduces `arch_free brute` exactly. For 021 the counts are
  1 4 12 28 68 164 388 884 1996 4560 10392 23428 52558 118026 264822 592374 1322604 (n ≤ 16, all 3 classes).
  The other five rank strings also match for n ≤ 12, and the expected mirror pairs (012/210, 102/201, 021/120)
  coincide. Through the replay harness, this ties the certified automaton to the rule as the paper states it.

## Issues (none affects the claim)

1. **§6 of the paper does not cover kagome** [write-up]. The rule bullets, the trimming sentence ("On the
   honeycomb and triangular lattices …") and the degree list name only Z², honeycomb and triangular. If
   kagome goes into the paper, add: kagome positions right, straight, left (straight is always position 2)
   with ranks 0, 2, 1 (straight > left > right, mirror 120 gives the same counts); the same translation-only
   trimming with K = 24; non-root degree ≤ 3; 3 root states (one per class). Also add a table row and the P
   row. The theorem itself needs no change, because Thm 4.1/Cor 5.3/Lemma 5.4 are general.
2. The results table says the rotation was "checked by rotcheck.py in the earlier round". That is now
   independently confirmed here (geometry + torus Euler check).
3. P_1 = 463731042915 lies 7.3·10⁻⁸ above the exact value 2^40 ξ(1) = 463731009115.85. It is valid; the
   closed form lets it be replaced by 463731009116.
4. The [literature] comparisons in the results file (2.277, 2.2648) were not checked by this referee.

— referee4 (Claude), 2026-12-05
