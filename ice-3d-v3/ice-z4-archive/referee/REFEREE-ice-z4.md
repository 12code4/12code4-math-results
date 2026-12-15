# Referee report: W(Z⁴) ≤ 4.4617572824 (problems/ice-4d, branch origin/claude/project-thread-hsde8o @ 50aecd35)

Referee: fresh Claude session, 2026-12-13. Adversarial brief: try to break Lemma C, Theorem T_4 and the n = 19 certificate. The referee wrote all of its own code (`ice-z4-ref/`). It read none of `problems/ice-4d/src/` or `check/progB/*.c|py`. It read only the notes, the journal, progB's README and the certificate data files.

## Verdict: **HOLDS** (two cosmetic fixes to the note are suggested in §5)

The mathematics checks out line by line. Two published theorems are used as black boxes and are tagged [literature]. The certificate was **re-evaluated exactly and in full** by independent code, and it reproduces the claimed maximum to the last digit.

---

## 1. Mathematics (notes/cover-4d.md)

### Admissibility ⇔ simple quotient graph — **[proved]** (checked by hand)
A loop means x ≡ x+e_i, so e_i ∈ Γ. A repeated edge {x,x+e_i} = {y,y+e_j} with (x,i) ≢ (y,j) forces one of three things:
- i = j: 2e_i ∈ Γ;
- i ≠ j, with x ≡ y: e_i − e_j ∈ Γ;
- i ≠ j, with x ≡ y+e_j: e_i + e_j ∈ Γ.

The nonzero vectors of ℓ¹-norm ≤ 2 are exactly ±e_i, ±2e_i and ±e_i±e_j. So the condition is the right one. Sublattices inherit it.

### Lemma C — **[proved]**, modulo [CI] and [BBC]
- **2-lift step.** Γ_{j+1} ⊂ Γ_j has index 2, and Z^d/Γ_{j+1} → Z^d/Γ_j is 2-to-1. Over the edge {x, x+e_i} of G(Γ_j) lie the two edges {x′, x′+e_i}, which form a perfect matching between the two fibres.
  - Because G(Γ_j) is simple, x and y are joined by at most one (i, ±) pair. So there are no other edges between those fibres, and none between fibres of non-adjacent vertices.
  - This is exactly CI's Definition 1.3 of a 2-cover. The note leaves the "no other edges" point implicit; see §5.
- **The chain reaches 2^tΓ.** After d steps each basis vector has been doubled once, so Γ_{dt} = 2^tΓ.
  - For dt ≤ j ≤ d(t+1) we have 2^{t+1}Γ ⊆ Γ_j ⊆ 2^tΓ, so the minimum norm of Γ_j is at least 2^t·minnorm(Γ), which tends to ∞.
  - The injectivity-radius argument is correct: if the minimum norm exceeds 2R+1, every R-ball of the quotient is isomorphic to the R-ball of Z^d.
  - So G(Γ_j) converges to Z^d in the Benjamini–Schramm sense.
- **Same limit as the tori.** Tori C_M^d with M ≥ 3 are simple, and they also converge BS to Z^d.
  - Interleaving the two sequences gives one BS-convergent sequence of bounded-degree simple Eulerian graphs.
  - By [BBC] Thm 1.3 its normalised log-count converges, so the 2-lift chain has the same limit as the tori. This also gives existence of W_d, and its independence of the subsequence.
  - The note does **not** need tori C_M^4 with M a multiple of the quotient period. The interleaving argument avoids that, correctly.
- **Monotonicity.** ε(H) ≤ ε(G)² while |V| doubles, so (1/|V_j|) log ε(G(Γ_j)) is nonincreasing. Its limit, log W_d, is therefore ≤ its first term. Correct.

### Theorem T_d — **[proved]**, given Lemma C
- **Admissibility of Γ = Λ×NZ (N ≥ 3).** A nonzero (y,z) ∈ Γ has |z| ≥ N ≥ 3 if z ≠ 0, and ‖y‖₁ ≥ 3 otherwise. Correct.
- **Structure of G(Γ).** It is N copies of C_Λ joined by vertical edges, because Γ is a product.
- **In-degree bookkeeping.** At vertex (s,z):
  - the vertical in-degree is a^{(z)}_s + 1 − a^{(z+1)}_s;
  - so the layer in-degree must be (d−1) − a^{(z)}_s + a^{(z+1)}_s.
  - This matches the definition of T_Λ. I re-derived it independently.
- **Trace.** ε(G(Γ)) = tr(T^N) ≤ 2^n ρ^N. Applying Lemma C and letting N → ∞ gives W_d ≤ ρ(T_Λ)^{1/n}. Correct.
- **Collatz–Wielandt.** Tv ≤ λv with v > 0 gives ‖T^k‖_∞ ≤ λ^k·max v/min v, hence ρ ≤ λ. No irreducibility is needed. Correct.
- **Sectors.** Popcount conservation follows from the edge count. Correct, but not needed, since the max is taken over all 2^19 states.

### Literature used — **[literature]**, read via WebFetch on 2026-12-13

**[CI] arXiv:1905.06678, Thm 1.7.**
- Statement: for any r and any 2-cover H of G, ε_r(G∪G) ≥ ε_r(H).
- The introduction states the Eulerian special case: ε(G∪G) ≥ ε(H) for any 2-cover H of an Eulerian G. Together with ε(G∪G) = ε(G)², this is exactly what the note uses.
- The k-cover version is only Conjecture 6.1, and it is correctly not used.
- CI's own Remark 3.4 runs the same argument on 2D tori: using the 2-covers T_{2n,m} and T_{n,2m}, they get ε(T_{n,m}) ≥ (4/3)^{3nm/2}. This is the d = 2 case of Lemma C, which is good corroboration.
- CI do not say whether multigraphs are allowed. That does not matter here, because every graph used is simple.

**[BBC] arXiv:2409.18012, Thm 1.3.**
- Statement: the parameter (1/v(G)) ln ε(G) is estimable for Eulerian graphs (all degrees even), and the limit exists along every BS-convergent sequence.
- BS convergence is defined for bounded-degree sequences (Def. 1.1). Simplicity is not discussed; again moot here.

## 2. Independent numerical sanity tests — `ice-z4-ref/test_theory.py`, log `test_theory.log` (35 s)
All of these are **[verified]**, using exact integers with my own quotient-graph builder (lattice membership by exact rational solve) and my own EO counter (dict DP, cross-checked against brute force).

- **EO counter.**
  - ε(K₅) = 24 and ε(C₃×C₃) = 148, by DP and by brute force.
  - The Z⁴ index-9 Lee quotient gives ε = 3230080 = ε(K₉) (OEIS A007079).
- **Lemma C inequality ε(lift) ≤ ε(base)² on explicit 2-lift chains:**

  | d | chain (index) | ratio ε(lift)/ε(base)² at each step | ε^{1/n} |
  |---|---|---|---|
  | 2 | 5 → 10 → 20 → 40 | 0.43, 0.26, 0.42 | 1.888 → 1.589, decreasing |
  | 3 | 7 → 14 → 28 | 0.34, 0.18 | — |
  | 4 | 9 → 18 | 0.29 | 5.287 → 4.932 |

- **All 61 admissible 2D quotients of index 5–16 with sides at most 8** (a later referee checked all 133 of index 5–16; smallest ε^{1/n} is 1.6458) give ε^{1/n} ≥ Lieb's (4/3)^{3/2} = 1.5396, as Lemma C predicts.
- **Theorem T trace identity.** I built T_Λ by enumerating every layer orientation and compared tr(T^N) with a direct EO count of the quotient G(Λ×NZ):

  | Λ | N | tr(T^N) | direct EO count | ρ^{1/n} |
  |---|---|---|---|---|
  | Z²-layer ⟨(5,0),(2,1)⟩ (d = 3) | 3 | 5745408 | 5745408 | — |
  | same | 4 | 691731712 | 691731712 | — |
  | Z³-layer ⟨(7,0,0),(2,1,0),(3,0,1)⟩ (d = 4, 21-vertex 8-regular quotient) | 3 | 263023761223680 | 263023761223680 | 4.637695 |

  The last ρ^{1/7} agrees with the journal's n = 7 value of 4.6376949. T was symmetric in every case.
- **Layer of the certificate.** ε(C₁₉(1,3,7)) = 214460608, counted directly. This equals T(0,0), the sector-0 value in the certificate.

## 3. The certificate Λ = ⟨(19,0,0),(3,1,0),(7,0,1)⟩ — **[verified (all 2^19 states, exact, independent code)]**

**Graph.**
- My quotient graph (exact membership test) has 19 vertices and 57 edges. It is simple and has no loops; the minimum ℓ¹ norm of Λ is 4, so Λ is admissible.
- Its labelled edge multiset is **identical** to the edge list in `results/cert/19_3_1_7_0_1.txt`. So the vector's site numbering refers to the right graph.

**Vector.** `19_3_1_7_0_1.u64.gz` has exactly 2^19 uint64 entries, all positive: min 2.49·10^18, max 2^62.

**Exact Tv.** `ice-z4-ref/tv.py` and `cert19.py` are my own numpy counter sweep. The edge order came from my own planner (`plan2.py`), with a 3-site output split.
- Arithmetic is done mod 2^64 and mod 2^61−1, then combined by CRT.
- The a-priori range is w(b) ≤ 2^57·max v = 2^119 < 2^125. This holds because each orientation of the 57 layer edges yields at most one a for a given b.
- Before the real run, the sweep matched brute-force T exactly on 4 small layers (n = 5, 7, 7, 8), with 2 edge orders, 3 split patterns and both moduli (`test_tv.py`, 24 cases).

**Result** (`finalize19.log`):
- **0 violations** of w(b)·D ≤ N·v(b) over all 524288 states, where N/D is the claimed max.
- The exact overall max **equals the claim**, 6907216109423827846143381671/3152754558121374. It is attained at 38 states, including b = 86709 and b = 88757 (the argmaxes progB reported for sectors 9 and 10).
- The per-sector maxima match `19_3_1_7_0_1.final.txt` and lie below the upward-rounded floats of program A (`19_3_1_7_0_1.A.txt`).
- In exact rational arithmetic, 4.4617572824^19 ≥ max and 4.4617572823^19 < max. So **ρ(T_Λ)^{1/19} ≤ 4.4617572824** holds, and the rounding is tight.
- Bonus: the lower Collatz–Wielandt bound (min ratio in sector 9) gives ρ^{1/19} ≥ 4.4617572823. The certificate is therefore essentially optimal for this Λ.

**Cost.** 4.7 min wall time on 4 cores (single-threaded numpy).

## 4. Literature — **[literature]**, quick search only
- I found no rigorous upper bound on W(Z⁴) better than the general ones (Las Vergnas ≈ 5.35; Schrijver's conjectured ε(K₉)^{1/9} = 5.287, which Lemma C proves for this lattice anyway).
- I found no rigorous lower bound above 4.4618. SVY arXiv:2611.29726 gives a general cycle-count lower bound; the ≈ 4.39007 evaluation is the authors' and was not re-checked here. Schrijver's is 4.375.
- The non-rigorous IMZ estimate for the 4⁴ torus (≈ 4.4409) is a quotient value. By Lemma C it should be ≥ W, and it is consistent with W ≤ 4.4618.
- Searches: arXiv/Google for "Eulerian orientations" with Z⁴ / four-dimensional / hypercubic / torus. Hits: IMZ 2409.04989, Isaev–Iyer–McKay cumulant expansion 2309.15473 (asymptotic, not a bound for fixed degree 8), HMIZ 2509.20671, SVY. None contradicts the claim.

## 5. Gaps and suggested fixes (none affects the result)
1. **Lemma C proof, 2-lift step.** Add one sentence: because G(Γ_j) is simple, these two edges are the only edges of G(Γ_{j+1}) between the two fibres, and there are no edges between fibres of non-adjacent vertices. This is what CI's Definition 1.3 requires.
2. **Certification paragraph, Collatz–Wielandt.** It contains a garbled half-sentence ("if ρ(M) is an eigenvalue with a nonnegative eigenvector w ≠ 0 of M^T... we use the version for M itself"). Delete it; the argument that follows is complete.
3. **Reliance on unrefereed-by-us literature.** The proof is only as good as [CI] Thm 1.7 and [BBC] Thm 1.3, which I read through a summarising fetch tool, not line by line. CI is published (Electron. J. Combin. 27(3) P3.25 per the search hit). I could not confirm BBC's publication status. A human should read:
   - CI Thm 1.7 and its proof in §3, including whether G may be disconnected or have parallel edges (irrelevant here, but worth a sentence);
   - BBC Thm 1.3 and its bounded-degree hypothesis.
4. **Optional.** Stating Lemma C with lim sup instead of lim would make the bound independent of [BBC] only if W is defined along 2^tΓ-compatible tori. As written, [BBC] is genuinely needed and is correctly invoked.

## What a human referee should look at
- The two cited theorems (item 3 above).
- The one-line in-degree bookkeeping in Theorem T. I re-derived it, and the trace identity is numerically confirmed for d = 3 and d = 4.
- Nothing in the certificate needs further checking: it has now been confirmed exactly by three implementations (program A float-up, program B exact, and this referee's exact numpy sweep).

## Files
`ice-z4-ref/`:
- `lib.py`: quotient graphs, EO counters.
- `test_theory.py` + `.log`: Lemma C and Theorem T tests.
- `tv.py`, `test_tv.py`: exact sweep and its brute-force validation.
- `plan.py`, `plan2.py`: edge-order planner.
- `order19.txt`: edge order used.
- `cert19.py` + `cert19_run.log`: the full exact Tv run.
- `finalize19.py` + `finalize19.log`: CRT and Collatz–Wielandt check.

To rerun:
```
zcat problems/ice-4d/results/cert/19_3_1_7_0_1.u64.gz > V19.u64
python3 cert19.py all
python3 finalize19.py
```
(about 5 min; the intermediate files V19.u64, w64.npy and wp.npy were deleted to save space.)

Total CPU used: about 15 core-minutes.
