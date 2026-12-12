# Adversarial referee: bond draft `paper/bond-488-4612/main.tex` (3 theorems), 2026-12-12
Fresh AI referee (Claude subagent; AI check, not human). Commit ae023ce4, branch claude/project-thread-q9oh0j.
Cloud container: 4 cores, 15 GB RAM, Python 3.13.18, gcc 13. Nothing was posted or uploaded, and no file was changed except this one.
The referee code was copied to `/tmp` and run there, so no build files were written into the repo.

## Verdict
**The mathematics holds, and so do all three theorems as stated** (conditional on BR Cor. 2.3 and the substitution principle, as the draft says).
I found no gap that breaks a proof and no wrong number. The fixes below are about citations and wording. One literature fix (F1) is needed before the draft is circulated.

## 1. Mathematics (Sections 2-5)
- **Substitution lemma, directions** [proved, checked line by line, L143-172]:
  - (a) lattice ≤_st reference, with the reference having no infinite cluster, gives θ = 0, so p ≤ p_c.
  - (b) lattice ≥_st reference, with the reference percolating, gives p_c ≤ p.
  - The path-cutting step uses only that the G_k share boundary vertices and that each vertex is in finitely many G_k. Correct.
- **Integer certificate lemma** (L250-261) [proved]: summing in−out ≤ W over an up-set U (with 0̂ ∉ U) gives 0 ≤ in_f(U) ≤ ΣW ≤ 2^K w(U). This works because no arc leaves an up-set.
  - The arcs only have to point upward; soundness does not need them to generate the order.
  - The max-flow reading (L263-266) gives in−out = W_x at nodes with W<0 and 0 ≤ in−out ≤ W_x at nodes with W>0. Correct.
- **Admissible references** (L225-239) [proved]: correct.
- **Labelled self-duality** (L195-209) [proved, recomputed]:
  - The three faces across BC, CA and AB of U_v are D_v, D_{v−e1} and D_{v−e2}.
  - φ(u) = −u + c maps v, v+e1 and v+e2 to the centroids of D_{−v}, D_{−v−e1} and D_{−v−e2}.
  - The image triangle is centred at the centroid of U_{−v}, so it is U*_{−v}, drawn in the standard way. The rotation preserves the cyclic order of the labels A, B, C.
  - The consistency check at L213 is correct: μ_ABC = μ_∅ ⇔ Σp − p_a p_b p_c = 1.
- **BR Cor. 2.3** [literature, re-read from arXiv:1001.4674]:
  - Hypothesis: a labelled 3-uniform plane hyperlattice isomorphic, as a labelled plane hyperlattice, to its dual.
  - μ may be any probability vector. Strict inequalities give percolation or exponential decay.
  - No symmetry of μ is needed, and the corollary has no non-degeneracy hypothesis. (Section 4 of BR assumes non-degenerate colourings, but Cor. 2.3 is not stated with that assumption.)
  - In any case all five entries of μ are positive in every certificate. For (3,4,6,4) I recomputed μ myself and all entries are about 0.14 or 0.28 (see §2), so L215 is true.
- **(3,4,6,4) construction** (Section 5) [proved by hand unless noted]:
  - Each up triangle U has exactly three adjacent down triangles, and z ∈ U lies in exactly two of them, so D1 < D2 is well defined.
  - Every edge lies in exactly one square. The squares (U,z) around z give 12 edges.
  - B-corners belong to one unit only. A-corner (U,D) belongs to the units of the 2 points of U∩D.
  - So units are edge-disjoint and meet only in A-corners.
  - R3 has 3·6 = 18 A-corner incidences, of which the 3 corners of U(0,0) are counted twice. That leaves 12 boundary corners. No other A-corner is shared, because two distinct up triangles share at most one point.
  - **Tiling:** ⟨(1,1),(2,−1)⟩ has determinant −3, so index 3. The differences (1,0), (0,1) and (1,−1) between the three corners are not in the lattice, so the three corners lie in distinct cosets and the translates of R3 tile the units [proved].
  - **Pieces:** each piece (U,z) lies in exactly one unit (that of z) and in exactly one generator (that of U). Generators share only the Z_z.
  - **Translation invariance:** lexicographic order on indices is translation invariant, so D1 < D2 is too, and the generators are translates with the same labels [proved].
  - **Non-crossing boundary:** not proved in the text (L395-396). It is checked by computer: the referee code asserts that every realised partition is non-crossing in the angular order. It holds for all 154 600 lattice and 28 657 reference partitions [verified, exhaustive over realised partitions].
- **My own generator check** [verified, exact, my code `/tmp/adv2/crit.py`, written from the L399-414 text only]:
  - With X, Y, W = (U,D(−1,0)), (U,D(0,−1)), (U,D(0,0)), the pieces are z0:(X,Y), z1:(Y,W), z2:(X,W). The order is not cyclic; this is the orientation slip noted in Entry 54.
  - crit = −329770678527472577403/1953125·10²⁷ (lower) and +4.941186614944885·10⁻¹³ (upper). Both equal the referee code exactly.
  - μ for the lower certificate ≈ (0.28707, 0.14190, 0.14201, 0.14195, 0.28707). All entries are positive and the pair entries are unequal, so the labelled form of BR is needed, as the draft says.

## 2. (3,4,6,4) re-run with the blind referee's code [verified]
**Code review** (`referee/geom.py, labels.py, laws.py, dp.py, nc.py, flow.c, certify.py`):
- It implements Section 5 as written.
- Side partitions are ordered (sep, aa, a1Z|a2, a2Z|a1, all), with a1 < a2 by lexicographic order of the D index. This is the order of L403-405.
- The two `.q` files equal the q vectors printed at L421-422 and L427-428 digit for digit. Both sum to exactly 1.
- The weights are w = Q − P (lower) and P − Q (upper), with W = ⌊2¹⁰⁰ w⌋ (Python floor, correct for negative values). Denominators are asserted as p_den³⁶ and q_den⁹.
- **Soundness does not depend on `flow.c`:**
  - a VERIFIED verdict needs the exact Python check of non-negativity, saturated source arcs, sink capacities and conservation;
  - a NOT VERIFIED verdict needs the residual cut to be closed and its exact rational w(U) to be negative.

**Weaknesses in the referee code** (none affects the verdicts):
- (i) `test_flow.py` for NC(5) samples random up-sets and only asserts lp ≤ best, so it is not exhaustive. NC(4) is exhaustive.
- (ii) The tiling of R3 is not checked in code. It is proved by hand above.
- (iii) The bottom node gets W = 2^(K+3). This is harmless: the node has no in-arcs, so it carries no flow.
- (iv) The run logs say "hex" in the `flow.c` header comment, but the code prints decimal. Cosmetic only.

**Self-tests re-run:**
- `nc.py`: |NC(n)| = Catalan and arcs = C(2n, n−2) for n ≤ 8. Merge arcs generate the order for n ≤ 7.
- `test_flow.py` passed.
- `labels.py`: 200 triangles, 320 squares and 121 hexagons in the interior match the square description. Every unit has 12 edges. 27/27 deep A-corners lie in 2 units.
- `geom.py`: 726 interior vertices, all (4; 3,4,6,4).

**Re-runs** (from a `/tmp` copy, one job at a time, about 26-38 s wall each):

| run | result | matches log |
|---|---|---|
| lower 0.5044672 | VERIFIED; maxflow = need = 246294256956186463639325472573 | yes, identical integers |
| upper 0.5418416 | VERIFIED; maxflow = need = 274795046367764936313551639373 | yes |
| lower 0.5044673 (control) | NOT VERIFIED; witness \|U\| = 54920, exact w(U) = −6.473183·10⁻⁸ | yes |
| upper 0.5418415 (control) | NOT VERIFIED; witness \|U\| = 34889, exact w(U) = −2.467187·10⁻⁷ | yes |

Realised partitions: lattice 154 600, reference 28 657 in all four runs. crit is −1.688426·10⁻¹³ and +4.941187·10⁻¹³.

Peak memory was not measured, because `/usr/bin/time` is missing. The logs record about 0.47 GB.

## 3. Numbers in the PDF [verified unless noted]
`main.pdf` has 8 pages and was built at 06:30, the same time as main.tex. Every number listed in the pdftotext output was checked:
- **p\* fractions:** 102229/156250 = 0.6542656, 6849781/10⁷, 78823/156250 = 0.5044672, 338651/625000 = 0.5418416, 221243/312500 = 0.7079776, 6830313/10⁷. All exact.
- **(4,8²) crit** [verified, exact rational arithmetic]: the closed form at L289 with the printed parameters gives exactly the logged rationals, −1.224617·10⁻¹² and +1.520412·10⁻¹². With y = 0 at the upper-bound parameters it gives −0.05354, matching "≈ −0.054" at L304.
- **(4,6,12):**
  - h1, h2 and b, and the lower piece law with ε = 20631/10⁶ (sum exactly 1), match `indep4_2026_12/4612_F_lower.log`, as does crit −2.236120·10⁻¹².
  - The upper piece law and μ (7 digits each), and crit 6.243350·10⁻⁷ (printed 6.2433), match `4612_F_upper.log` and the json.
- **(3,4,6,4) q and crit:** as in §1-2.
- **Poset sizes, recomputed by formula:**
  - Catalan(12) = 208 012 and C(24,10) = 1 961 256;
  - Catalan(14) = 2 674 440 and C(28,12) = 30 421 755;
  - Catalan(16) = 35 357 670 and C(32,14) = 471 435 600.
  - All match the draft.
- **Realised counts** (from the logs): 2 521 038 (B4×3, `indep4/488_B4x3_lower.log`), 199 004 (B3×3), 196 634 (F, `referee_2026_12_07`), 154 600 (R3). All match.
- **Controls table (L456-461):**
  - −1.12·10⁻⁷, −9.63·10⁻⁸, −1.27·10⁻⁸ and −2.67·10⁻⁷ match `indep4` (−1.120624·10⁻⁷, −9.631464·10⁻⁸, −1.268383·10⁻⁸, −2.674817·10⁻⁷).
  - −6.47·10⁻⁸ and −2.47·10⁻⁷ match my re-runs.
- **Other numbers:**
  - B3×3: 0.6542313 (`488_B3x3_lower.log`) and 0.6862401 (Entries 7-8, SUMMARY) match.
  - B2×2 [0.6535541, 0.6930170] matches the `indep4` logs.
  - The 5 GB peak matches Entry 50 (4.8 GB).
  - The numerical values 0.6768031244 and 0.6937331249 [literature, Scullard–Jacobsen Table I: 0.67680312439…, 0.693733124922] match.
  - 0.52483 [literature, Par07: 0.52483258] and RW07 [0.5246, 0.5251] [literature, re-read] match.

## 4. Fixes (line numbers in main.tex)
**F1 (literature; needed before circulation): the draft omits a prior rigorous (3,4,6,4) bound that the lab has read** [literature].
- Riordan–Walters (re-read today) attribute the remark "two have width a little under 0.01, but many have width 0.1 or even 0.2" to their reference [25]. That reference is **Parviainen–Wierman, "Ordering bond percolation critical probabilities" (2002)**, not the 2005 Congr. Numer. paper.
- Parviainen's 2004 thesis, Table 4.2, read in Entry 57, gives **(3,4,6,4) ∈ [0.4106, 0.5955]** from that 2002 report.
- The draft cites neither source. A reader is left to assume that no earlier bound exists, although our interval lies strictly inside [0.4106, 0.5955].
- **Fix at L81-86:**
  - Cite the 2002 report, and/or the thesis Table 4.2, with the interval.
  - Drop or soften the unverified description of [PW05] at L82-84. "collected by", "including those of degree four" and "together with substitution bounds" were not read; only the title supports "inclusions".
  - Suggested truthful wording, with no "best", "first" or "newest":

    > "Parviainen and Wierman [PW02] gave the rigorous bounds 0.4106 ≤ p_c ≤ 0.5955 (see also [Par04, Table 4.2]); further bounds via lattice inclusions are in [PW05]. The interval of Theorem 3 lies inside [0.4106, 0.5955]."

  - If the owner prefers not to mention that PW05 was unread, the sentence above makes no claim about it either way. I advise against writing "newest" in the text, because it is itself a priority-type claim; the date conveys it.
  - **Bib entries to add:**
    - R. Parviainen, *Connectivity Properties of Archimedean and Laves Lattices*, PhD thesis, Uppsala University, 2004. The author, title, university and year are confirmed by a dissertation index. The series "Uppsala Dissertations in Mathematics 34" comes from Entry 57 and was not re-checked.
    - The 2002 U.U.D.M. report (2002:44). Check the author order: RW write "Parviainen and Wierman", Entry 57 writes "Wierman–Parviainen".
- **Side note for JOURNAL Entry 57 [heuristic → weaker]:** its argument that the 2005 table has the same intervals relied on RW's remark, but RW's remark is about the 2002 report. So that argument is evidence about the 2002/2004 table only, not about PW05. The status of PW05's (3,4,6,4) interval is still unknown (Q33).

**F2 (abstract L44-45 and intro L77, wording):**
- "For the first two lattices the best published rigorous bounds we know of": for the third lattice, add the earlier interval neutrally, without "best". For example: "for (3,4,6,4), earlier rigorous bounds are [0.4106, 0.5955] (Parviainen–Wierman 2002)".
- L77: "these" follows the kagome and (3,12²) mentions, so it is ambiguous. Write "For (4,8²) and (4,6,12) these were, to our knowledge, ...".
- No sentence in the draft claims novelty, "first" or "best" for (3,4,6,4). Checked by grep for first, best, new, novel, improv, record, sharp and tight.

**F3 (L79):** "lie inside both brackets below" should read "all three brackets", or name them. There are now three theorems. The (3,4,6,4) values 0.52483 and RW [0.5246, 0.5251] are inside [0.5044672, 0.5418416].

**F4 (bibliography):**
- **Par07** (L523): add the journal version, J. Phys. A: Math. Theor. 40 (2007) 9253–9258, doi:10.1088/1751-8113/40/31/005 [literature, arXiv abs page].
- **MW05** (L518): correct as cited (CPC 14 (2005) 549–566). Optionally add issue (4) and doi:10.1017/S0963548305006802 [literature, CUP page].
- **BR10:** Bolyai Soc. Math. Stud. 21 (2010) [literature, Springer page]. Pages 131-217 were not shown on the page I could fetch; Entry 52 confirmed them.
- **Wie17:** volume, number and year are confirmed via Scullard–Jacobsen's bibliography. The DOI 10.1088/1751-8121/aa76f0 could not be re-checked today (no reachable page); Entry 56 read the IOP abstract.
- **PW05:** as given (Congr. Numer. 176, 89-128), not re-checked.
- **Unchanged:** KKO77, Str65, RW07, SJ20, Wie90, Wie02, Wie16 and WYH15 match the earlier checks (Entry 52) and today's pages where reachable.

**F5 (abstract L51-52 vs L469-471):** "Each certificate was checked by at least three separately written programs", but for (3,4,6,4) two of the three share the region and unit-law code (said at L470). Make the abstract consistent, e.g. "by three programs, at least two of them independent".

**F6 (L263):** "In practice ... K = 58 or 59" is true of the main programs only. The (3,4,6,4) referee checker uses K = 100, and one checker uses 2⁹⁶ fixed point. Say "the main programs use K = 58 or 59; the checkers use larger K".

**F7 (L455, table header):** "min_U w(U)" is not exactly what is printed. The values are w(U) at the min-cut up-set of the rounded weights W, which agrees with the true minimum to within |U|·2^−K, far below the printed digits. Write "w(U) at a violating up-set" instead.

**F8 (L147, minor):** the lemma says "ℛ a random graph", but the references are random partitions. Add: "a random partition of a set S is identified with the graph on S that joins each block by a path."

**F9 (L395-396, minor):** the outer-face (non-crossing) claim for R3 is stated without argument. Add "(checked by computer: every realised partition is non-crossing in this order)" or a one-line planar argument.

**F10 (notation, minor):** the 5-vectors use three different orders:
- μ = (ABC, AB|C, AC|B, BC|A, ∅) (L178);
- the (4,6,12) piece law (all, …, sep) (L333);
- the (3,4,6,4) law q = (sep, aa, 1, 2, all) (L402).

Use one order, or flag the reversal at L402.

**F11 (phrasing that reads as non-standard or AI-like):**
- L85, L242, L359: "free law(s)" → "arbitrary law(s)" or "an unconstrained probability law".
- L241-242: "This lets the references below carry free laws on small random partitions, chosen by optimisation" → "The references below may therefore use arbitrary laws on small random partitions; we choose them numerically."
- L336 "The orientation matters:" and L412-413 "The labelling matters because" → "The orientation is essential: ..." and "The labelling is needed because q₁ ≠ q₂ ...".
- L466-467: "far beyond any rounding effect" → "far larger than the rounding error |U|·2^−K".
- L482: "Keeping part of each substituted polygon is what moves the bounds." → "The improvement comes from keeping part of each substituted polygon in the reference."

**F12 (source hygiene, before any release):**
- L1-5 are TeX comments with internal notes ("Unpublished; do not circulate", journal entries, the thesis range). L503 holds a TODO. These would travel with an arXiv or Zenodo source; strip them.
- `paper/bond-488-4612/README.md` is stale: it lists two lattices and "7 pages".

## 5. Things I could not do
- I could not confirm the Wie17 DOI first-hand today, or the BR10 page range from the Springer page.
- PW05 and the 2002 U.U.D.M. report were not read: no copy was reached, and no attempt was made beyond search.
- Peak memory was not measured (no `/usr/bin/time`).

— Claude (adversarial referee subagent)
