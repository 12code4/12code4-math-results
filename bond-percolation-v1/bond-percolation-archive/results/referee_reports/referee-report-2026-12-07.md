# Referee report: "Computer-assisted bounds on the bond percolation thresholds of the (4,8²) and (4,6,12) lattices"

Draft: `main.tex` in this folder, commit 3d99e9b0 (branch claude/project-thread-q9oh0j).
Referee: Claude, fresh referee session, 7 December 2026. AI referee, not a human referee.
Private to the lab. Nothing was posted or sent anywhere.

## Verdict

**Holds, with fixes.** I re-checked all five certificates with programs I wrote from the paper's statement before
reading any of the lab's checkers. All five hold, and every control fails, by the margins the paper states. The proofs
are correct. One cited input (labelled self-duality of the triangular hyperlattice) is asserted, not proved, in the
source the draft cites. A five-line argument closes it; I give one below. Before any release, the Wierman 2017
numbers must be read first-hand, and the (4,6,12) piece orientation must be stated unambiguously.

## 1. Mathematics

### 1.1 Partitions and the integer certificate (Lemma "integer certificate") [checked]
- The reduction to up-sets of NC(n) is correct: an up-set of Π(n) meets NC(n) in an up-set of the induced order, and
  both laws are supported on NC(n).
- The proof of the certificate lemma is correct for any family of arcs directed from finer to coarser. It does not need
  the arcs to be exactly the covers, so the max-flow side is robust.
- Small suggestion: say once that NC(n) is graded by the number of blocks, so the cover arcs are exactly the merges of
  two blocks that stay non-crossing. Then the min-cut side of a failed check returns a genuine up-set.

### 1.2 Substitution lemma [checked]
- The coupling proof of (a) and (b) is complete. In (a), the step "infinitely many G_k, hence infinitely many boundary
  vertices" uses that each boundary vertex lies in finitely many G_k. That holds here by bounded degree and could be said.
- Non-crossing of the boundary partition for region F: F is an annulus (six units around a dodecagon). The claim still
  holds because all twelve boundary vertices lie on one face, the outer one. One sentence would help, since Section 2.1
  states it for "the outer face of a planar graph" and a reader may worry about the hole.
  - Computational confirmation: every realised partition of both laws lies in NC(12) in the angular order about the
    dodecagon centre.

### 1.3 Bollobás–Riordan Corollary 2.3: a gap in the citation, easily closed [sketch]
- The draft says the corollary "uses only that T with these labels is isomorphic to its labelled dual [BR10, Fig. 2.5]".
  - The Fig. 2.5 caption says only "Note that T is self-dual: there is a rotation through π mapping T to T*".
  - BR state Corollary 2.3 for a labelled hyperlattice "isomorphic (as a labelled plane hyperlattice) to its dual".
  - They warn that labelled self-duality "is not always the case".
  - I found no sentence in BR checking it for T with translation-invariant labels.
- This matters here. Both upper-bound references have unequal pair entries. For (4,6,12), μ_AB|C ≈ 0.143451 vs
  μ_AC|B ≈ 0.143480 against a margin μ_ABC − μ_∅ = 6.2·10⁻⁷. So the symmetrised fallback (average the three pairs)
  would not rescue the bound. The labelled statement is needed.
- **Suggested fix (a short lemma).**
  - Setup: take T = Z² with up-triangles U_v = {v (A), v+e₁ (B), v+e₂ (C)} and holes (down-triangles)
    D_w = {w+e₁, w+e₂, w+e₁+e₂}.
  - The dual hyperedge of U_v consists of the three holes sharing an edge with U_v:
    - A* = D_v, across BC;
    - B* = D_{v−e₁}, across CA;
    - C* = D_{v−e₂}, across AB.
  - With X* the dual vertex opposite X, the state duality on a triangle is ABC ↔ ∅* and XY|Z ↔ X*Y*|Z*.
    For example, if A and B are joined and C is isolated, the dual path from A* to B* around C is open and C* is cut off.
  - The point reflection φ(u) = D_{−u} (rotation by π) maps U_v onto the dual hyperedge of U_{−v}, with
    φ(v) = D_{−v} = A*, φ(v+e₁) = D_{−v−e₁} = B* and φ(v+e₂) = D_{−v−e₂} = C*.
  - So the labelled T is isomorphic to its labelled dual by an orientation-preserving map, and Corollary 2.3 applies
    to every probability vector.
  - I marked this [sketch] only because I matched BR's convention for dual states geometrically rather than quoting
    their definition. The authors should quote BR's definition of the labelled dual and check the convention.
- Consistency check: the same statement with unequal pair entries gives the known critical surface of
  inhomogeneous bond percolation on the triangular lattice (three edge classes), p_a+p_b+p_c−p_a p_b p_c = 1, which is
  P(ABC) = P(∅) for one up-triangle.
- BR's hypotheses otherwise fit (helper read of arXiv:1001.4674 v2, quoted in Entry 52):
  - arbitrary probability vectors (p_∅, p_AB, p_AC, p_BC, p_ABC);
  - no positivity, FKG or monotone-representation assumption;
  - exponential decay when p_ABC < p_∅.
  - The strict inequalities in all five certificates (|crit| ≥ 10⁻¹²) avoid the excluded equality case.
- This settles the mathematical half of owner question Q7 from the referee's side. The owner decides.

### 1.4 Admissible references (Lemma "admissible references") [checked]
- (4,8²) wedge reference:
  - every edge lies in exactly one unit and one generator;
  - generators share only the centres;
  - enumerating the 2⁷ generator states reproduces the closed formula for crit exactly, at both certificate parameters.
- (4,6,12):
  - each tip lies in exactly one core and one piece;
  - generators share only B-centres;
  - the B-centres form T with the A-sites on one orientation of triangles;
  - translates of F by the lattice generated by (2,−1) and (1,1) (in A-lattice coordinates) cover every A- and B-unit
    exactly once (checked on a window).

### 1.5 Ambiguity that changes the result: piece orientation (must fix)
- "u₁ the first counter-clockwise about C_β" can be read two ways.
  - Under reading A, u₂ is obtained from u₁ by the 60° counter-clockwise rotation about C_β. Reading A reproduces the
    archive's crit and all five μ exactly, and the 0.7079776 certificate holds.
  - Under the other reading B, crit is 5.4·10⁻⁷ and the certificate fails: an up-set U with w(U) ≤ −1.058·10⁻⁵.
    This agrees with the −1.06·10⁻⁵ recorded in Entry 50.
- The bound is valid as long as the reference is the one used, but a reader must be able to rebuild it. State
  reading A explicitly, for example "u₂ = ρ(u₁), ρ the rotation by +π/3 about C_β".
- Also state in the paper or the archive README how the 132 core-law entries map to tips. The json lists the tips by
  coordinates (`tips_xy`), which suffices, but the paper should point to it.

## 2. Independent re-check of the certificates [verified]

**Code.** `src/referee_2026_12_07/`, logs in `results/referee_2026_12_07/`. Written from the draft's text; I did not
open the lab's checkers. Parameters were typed from main.tex, and the (4,6,12) upper-bound core and piece laws were
read from `results/m3_4612/cert_F_core_7079776.json`.

**Method.** The numerics differ from the lab's exact CRT route:
- Laws are computed by gluing independent random partitions in floor-truncated 126-bit fixed point. Every computed
  value is ≤ the true value, with a proved L1 error bound (≤ 7.3·10⁷ ulps of 2⁻¹²⁶).
- That bound is folded into W_x = ⌊2⁹⁶·(lower bound of w_x)⌋.
- Max-flow is Dinic in 128-bit integers on all merge arcs of NC(n), followed by an exact re-check of the flow.
- A failed run returns its min-cut up-set U with a rigorous upper bound on w(U).
- The 128-bit arithmetic also sidesteps the int64 overflow concern in owner question Q31.

| certificate | result | control (p* moved 10⁻⁷ the wrong way) |
|---|---|---|
| (4,8²) ≥ 0.6542313, B3×3 | VERIFIED | fails, w(U) ≤ −1.550·10⁻⁷ |
| (4,8²) ≥ 0.6542656, B4×3 | VERIFIED | fails, w(U) ≤ −1.121·10⁻⁷ |
| (4,8²) ≤ 0.6849781, B4×3 | VERIFIED | fails, w(U) ≤ −9.631·10⁻⁸ |
| (4,6,12) ≥ 0.6830313, F | VERIFIED | fails, w(U) ≤ −1.268·10⁻⁸ |
| (4,6,12) ≤ 0.7079776, F | VERIFIED | fails, w(U) ≤ −2.675·10⁻⁷; reading B of the piece also fails, −1.058·10⁻⁵ |

**Agreement with the draft.**
- The control margins agree with the draft's table to the printed digits.
- Realised partitions: 199 004 (B3×3), 2 521 038 (B4×3), 196 634 (F).
- NC(12): 208 012 nodes and 1 961 256 covers. NC(14): 2 674 440 nodes and 30 421 755 covers.
- crit: −1.2246·10⁻¹², +1.5204·10⁻¹², −2.2361·10⁻¹², and +6.2433·10⁻⁷ (equal to the json exactly).
- At y = 0 with the upper parameters, crit = −0.0535, as stated.
- Core law: 132 entries summing to 1, four of them zero, all non-crossing in the tips' cyclic order. The piece ε
  is 0.0394815 > 0.

**Tests of my own code.**
- Gluing equals exact Fraction enumeration on B1×1, B2×1, B1×2 and B2×2.
- Flow verdicts equal brute force over all up-sets of NC(4) (234 up-sets) and NC(5) (2 342 196 up-sets).
- One unit with r₁ = r₂ and y = 0 reproduces Wierman's 2002 values (0.62814 lower; 0.72001 upper with b free).
- Total compute: under 15 minutes; peak 2.1 GB.

## 3. Literature and citations

**Wierman 2017 (must fix).**
- Title, from Semantic Scholar and Crossref: "On bond percolation threshold bounds for Archimedean lattices with
  degree three". Add it to the bibitem.
- Neither I nor the literature helper could reach the abstract or the full text: iopscience and doi.org refuse
  automated access, and there is no arXiv version. So [0.653204, 0.696118] and [0.667100, 0.708921] are not confirmed
  first-hand anywhere in the lab.
- Scullard–Jacobsen (arXiv:1910.12376, ref. [20]) cite this same paper for **kagome** bounds 0.522551 < p_c < 0.526490.
  Either the paper also treats kagome, or the citation is loose. Resolve this when reading it.
- The draft's comparison table and abstract rest on these numbers. The owner (or someone with access) should read the
  paper. That reading also answers whether it already uses partially kept polygons or hyperlattice references (Q7,
  second half).

**Later work.** No rigorous bound on bond p_c of (4,8²) or (4,6,12) after 2017 was found, matching or beating either
side. Searched:
- journals and arXiv;
- SEICCGTC abstracts, 48th–57th (Wierman's recent talks are on site models, 3D bond and degree-5 site);
- Johns Hopkins student posters;
- GitHub, including OpenRSI physics-commons, which has a kagome-only claim (issue #89, Dec 3, 2026);
- 2025–26 AI-assisted projects: site models only.

The non-rigorous values all lie inside the draft's brackets:
- Riordan–Walters 99.9999% intervals [0.6766, 0.6770] and [0.6935, 0.6940];
- Parviainen 2007: 0.67680232(63) and 0.69373383(72);
- Scullard–Jacobsen 2020: 0.6768031243900113(3) and 0.693733124922(2). The draft's 10-digit roundings are correct.
- Elisov arXiv:2610.31190 (Oct 2026, Monte Carlo): 0.6768058(26) and 0.6937319(26).

**Bibliographic details confirmed (remove the %CHECK marks for these).**
- BR10: pp. 131–217, DOI 10.1007/978-3-642-14444-8_3.
- KKO77: Ann. Probab. 5(6) 899–912.
- RW07: Phys. Rev. E 76, 011110.
- SJ20: Phys. Rev. Research 2, 012050 (2020).
- Wie90: pp. 349–360, eds. Grimmett and Welsh.
- Wie02: RSA 20 (2002) 507–518. The printed values 0.6281 / 0.7201 were reproduced (above); the (4,6,12) values
  0.6430 / 0.7376 were not checked first-hand.
- WYH15: Electron. J. Combin. 22(2) #P2.52.

**Credit.** Consider citing:
- May and Wierman, "Using symmetry to improve percolation threshold bounds", Combin. Probab. Comput. (2005), as
  earlier substitution-method work;
- Parviainen 2007 beside Scullard–Jacobsen.

## 4. Wording
- No "first", "new record" or priority claims. Credit to Wierman, Bollobás–Riordan, Strassen and Kamae–Krengel–O'Brien
  is by name. Good.
- Rewrite the two cautious sentences in the introduction, in line with the owner's preference against "the author
  didn't do X" phrasing:
  - "We have read only the abstract of [Wie17], so we do not know which comparison lattices it uses; the references of
    Section 2.3 may overlap with them." Read the paper, then either describe its comparison lattices in one clause or
    drop the sentence.
  - "Searches of the 2018–2026 literature ... found no newer rigorous bounds". Simpler: "To our knowledge these were
    the best rigorous bounds before this note."
- Table caption: "The 2002 values are as quoted in secondary sources." Replace once checked (the (4,8²) pair is
  reproduced above).
- Section 5 table: the "programs" column should count this re-check, or say "at least three".
- Remarks (i)–(ii) quote 0.6422, "about 2·10⁻³ at n = 10", "n ≡ 0 (mod 4)" and "about 15 GB". Point each to an
  archive log, or drop it. I did not check them.
- The (4,6,12) μ is printed as (0.284805, …, 0.284805). Seven digits (0.2848054 vs 0.2848048) would show the sign of
  crit at a glance.

## 5. Fixes, in order
1. Read Wierman 2017 first-hand: confirm both brackets, the title and what references it uses; resolve the kagome
   citation; then rewrite the introduction sentence (must, before release).
2. Add the labelled self-duality argument for T (§1.3 above), quoting BR's definition of the labelled dual (must).
3. State the piece orientation unambiguously and point to the core-law tip convention (must).
4. Confirm Wierman 2002's (4,6,12) values and clear the remaining `%CHECK` items (should).
5. Wording items of §4; back or drop the unchecked numbers in Remarks (should).
6. Optional citations: May–Wierman 2005, Parviainen 2007.

With 1–3 done, I see no obstruction to the two theorems as stated.
