# Referee report: "Certified bounds for the ice model on Z^3 and Z^4", version 3

Referee: fresh adversarial session, 13 Dec 2026. Paper: `/home/user/referee-v3/ice-z3-z4-v3.tex` (identical to `arch/ice-z4/paper-v3.tex`, `math-lab/drafts/ice-v3/main.tex` and `math-lab/_zenodo/ice/ice-z3-z4-v3.tex`; the PDF next to it matches a fresh compile). All my own code is in `/home/user/referee-v3/work/`. I formed my view, and ran my own exact recheck, before reading the earlier report `arch/ice-z4/referee/REFEREE-ice-z4.md`.

## Verdict: HOLDS WITH FIXES

- **Theorem 13, W_4 ≤ 4.4617572824, holds.** Lemma 11 (admissible quotients), Theorem 12 (T_4) and their uses of Csikvári–Imolay and Bencs–Borbényi–Csikvári are correct.
- **I re-evaluated T_Λ V exactly on all 2^19 states with my own code.** I got the same maximum ratio, the same 38 maximising states and the same 10-decimal bound.
- **I also reproduced the other three rows of the Z^4 table exactly.**
- **The Z^3 text is v2 unchanged** (checked by diff), and every Z^3 number is consistent with its stated fraction.
- **Two statements in Section 7 are wrong** (problems 1 and 2 below). Neither affects any theorem.

---

## REAL problems

**1. False 11-decimal bound attributed to the first program** (Sect. 7, Certificate paragraph, l. 270: "the first program gives the bound $\rho(T_\Lambda)^{1/19}\le4.46175728230$").
- Program A's upward-rounded maximum, 2190851200779.6877 (`results/cert/19_3_1_7_0_1.A.txt`), gives ρ^{1/19} ≤ 4.4617572823032. The paper truncated this value instead of rounding it up.
- The stated inequality is in fact false. The exact minimum ratio over |b| = 9 is 2190851200774.6123…, which gives ρ(T_Λ)^{1/19} ≥ 4.4617572823026 > 4.46175728230.
  - I checked this exactly: (min ratio) > 4.46175728230^19 is True.
  - 4.46175728230^19 is also below both the exact maximum and program A's float maximum.
- Fix: write 4.46175728231. Its 19th power is ≥ 2190851200779.6877, checked exactly. See wording fix W1.
- The theorem itself uses 10 decimals and is unaffected.

**2. Wrong count in the Checks paragraph** (Sect. 7, l. 293: "on all $61$ admissible $\Gamma\subset\Z^2$ of index $5$ to $16$").
- There are **133** admissible sublattices of Z^2 of index 5–16, in Hermite normal form ⟨(a,0),(b,c)⟩.
- The check behind "61" (`referee/scripts/test_theory.py`, l. 45–46) loops only over a, c ≤ 8. It therefore misses, for example, ⟨(13,0),(5,1)⟩. With a, c ≤ 8 the count is exactly 61, which I confirmed.
- Up to the 8 signed permutations there are 42 classes, so 61 is not a class count either.
- I ran the check on all 133 lattices (`work/z2check.py`). All satisfy ε^{1/n} ≥ (4/3)^{3/2}, with minimum 1.64582. So the claim survives with the corrected count. See W2.
- The earlier referee report repeats "61". It should be corrected too, since it ships in the archive.

**3. (Minor, accuracy of method description.) Who produced the test vector** (Sect. 7, l. 268: "it produces a test vector by power iteration").
- JOURNAL Entry 4 §2 and `src/q3.sh`/`src/piter.py` show that the final pipeline ran the power iteration with `src/progBi.c`, a copy of the second program's kernel, not with the first program.
- The iteration was done this way at least from Entry 4 on, when this Λ was certified. I could not tell from the files with certainty which kernel produced this particular V.
- This does not affect validity: the certificate is checked on the stored V. But the paper's description of the three programs should be accurate. See W3.

**4. (Minor, the stated justification for exactness is not sufficient for one of the programs.)** (Sect. 7, l. 268: "$(T_\Lambda V)(b)\le 2^{57}\max V<2^{125}$").
- The third program works modulo 2^64 and 2^61−1, whose product 2^125 − 2^64 is **less** than 2^125. So "product exceeds 2^125", which the sentence implies, is false for that program.
- The true a priori bound is 2^57·max V = 2^57·2^62 = 2^119, since max V = 2^62 exactly. Both programs' moduli exceed that, so the computation is fine. See W4.

I found no error in Lemma 11, Theorem 12, the admissibility ⇔ simplicity claim, the index ≥ 7 remark, the K_9 example, or the Z^3 sections.

**Hunt for counterexamples.**
- The 2-lift step needs simplicity. A loop gives an edge inside a fibre; a parallel pair breaks the "only edges between the fibres" claim. Admissibility excludes both, and the proof uses it at exactly that point.
- For non-admissible quotients I tried doubled cycles and the 2×N cylinders. The quotient values stay above W (for example, the doubled cycle has per-vertex value → 2). So the hypothesis is a hypothesis of the proof, and I found no counterexample to the inequality.
- On all 133 admissible quotients of Z^2 the inequality holds.

---

## WORDING / TYPO fixes (exact replacements in the .tex)

**W1 (problem 1)**
- old: `the first program gives the bound $\rho(T_\Lambda)^{1/19}\le4.46175728230$.`
- new: `the first program gives the bound $\rho(T_\Lambda)^{1/19}\le4.46175728231$.`

**W2 (problem 2)**
- old: `on all $61$ admissible $\Gamma\subset\Z^2$ of index $5$ to $16$.`
- new: `on all $133$ admissible $\Gamma\subset\Z^2$ of index $5$ to $16$.`

**W3 (problem 3)** Use this only if the 19_3_1_7 vector came from `piter.py`, which is what JOURNAL Entry 4 indicates.
- old: `on an array indexed by the partial in-degrees of the sites; it produces a test vector by power iteration, rounds it to a vector $V$ of positive integers`
- new: `on an array indexed by the partial in-degrees of the sites. A test vector, obtained by power iteration (run with the kernel of the second program below), is rounded to a vector $V$ of positive integers`
- Check that the rest of that sentence still reads correctly afterwards. It continues "…and computes $T_\Lambda V$ with the rounding mode set upward", and the subject should be "the first program".
  - Suggested full replacement of the sentence tail: `…$2^{62}$), and the first program computes $T_\Lambda V$ with the rounding mode set upward.`

**W4 (problem 4)**
- old: `(for instance $(T_\Lambda V)(b)\le 2^{57}\max V<2^{125}$, since each orientation of the $57$ edges contributes to at most one $a$)`
- new: `(for instance $(T_\Lambda V)(b)\le 2^{57}\max V\le 2^{119}$, since each orientation of the $57$ edges contributes to at most one $a$)`

**W5 (optional clarity; Lemma 11 proof).** The proof should also rule out edges inside a fibre, which needs "no loops".
- old: `and there are no edges between the fibres over non-adjacent vertices.`
- new: `and there are no edges inside a fibre or between the fibres over non-adjacent vertices.`

**W6 (optional; Las Vergnas's bound depends on the girth).**
- old: `the bounds of Schrijver~\cite{Schrijver83} and Las Vergnas~\cite{LasVergnas90} for $8$-regular graphs give`
- new: `the bounds of Schrijver~\cite{Schrijver83} and Las Vergnas~\cite{LasVergnas90} for $8$-regular graphs (of girth $4$ for the upper bound) give`

**W7 (optional; notation reuse).** Section 7 redefines $H_\Lambda$ and $T_\Lambda$, already used for Λ ⊂ Z^2 in Section 3 with in-degree 2−a+b.
- old: `For an admissible $\Lambda\subset\Z^{3}$ of index $n$ let $H_\Lambda=G(\Lambda)$,`
- new: `For an admissible $\Lambda\subset\Z^{3}$ of index $n$ let (in this section) $H_\Lambda=G(\Lambda)$,`

**Zenodo description (`zenodo-description.html`)**
- Z1: `shows that the 19-th root` → `shows that the 19th root`.
- Z2, licence mismatch:
  - The paper says programs, certified brackets, test vectors and certificates accompany it "under the MIT licence".
  - The Zenodo notes say "certificates and data CC BY 4.0; source code MIT (LICENSE-MIT inside the archive)".
  - The Z^4 archive's licence file is named `LICENSE`, not `LICENSE-MIT`, and its README says "Code: MIT licence (LICENSE). Text: CC BY 4.0."
  - Make the three agree. For example:
    - in the paper, `The following accompany this note, under the MIT licence:` → `The following accompany this note (programs under the MIT licence, data under CC~BY~4.0):`;
    - in the notes, `LICENSE-MIT inside the archive` → `LICENSE in the Z<sup>4</sup> archive, LICENSE-MIT in the v2 archive`. Check the v2 archive name before using this.
- Z3 (optional): the credits line could add "the OEIS", which is newly cited in v3.

**Archive (`ice-z4-archive.zip`, not the paper)**
- A1: in `README.md`, `ice-z4-vector-19_3_1_7_0_1.u64.gz` (Theorem 7.4) → `(Theorem 13)`. The paper numbers its results consecutively: the Z^4 theorem is Theorem 13, the lemma is Lemma 11 and T_4 is Theorem 12.
- A2: `notes/cover-4d.md` line 30 still has the garbled half-sentence "if ρ(M) is an eigenvalue with a nonnegative eigenvector w ≠ 0 of M^T... we use the version for M itself:". Delete it. This was the earlier referee's fix 2, which was never applied to the note.
- A3: the earlier referee report (`referee/REFEREE-ice-z4.md` §2 and `test_theory.log`) says "All 61 admissible 2D quotients". It should say "61 of the 133 (those with a, c ≤ 8)", or be rerun with the loop bounds fixed.

---

## Style rules (item 5): all satisfied
- Page 1 shows only "JUAN HERNANDEZ" under the title. The end block has "Independent researcher with 12code4" and "Email address: one@12code4.com".
- There is no ORCID in the .tex or the PDF metadata. The PDF Title and Author fields are empty.
- There are no "first", "novel" or "new bound" claims. Every occurrence of "first" is "first axis" or "first program". The phrase "The 4×6 row is the best untwisted bound" is factual.
- Prior work is cited neutrally, and there is no comparison-section narrative.
- AI use is disclosed in the final unnumbered section.
- There are no `%` comments or TODO/CHECK markers in the .tex; the v2 review comments were removed.

## Compilation (item 6)

```
cd work/tex && pdflatex -interaction=nonstopmode ice-z3-z4-v3.tex   # twice
grep -i "warning|overfull|underfull|undefined" ice-z3-z4-v3.log  -> nothing (only the infwarerr package line)
```

- The PDF has 11 pages.
- There are no undefined references, no overfull or underfull boxes and no rerun request.
- `pdftotext` of my build and of the supplied PDF give identical text.

---

## What I verified, and how

### Mathematics (by hand)
- **Admissible ⇔ simple.**
  - A loop means e_i ∈ Γ.
  - A parallel pair {x,x+e_i} = {y,y+e_j} forces 2e_i, e_i−e_j or e_i+e_j ∈ Γ.
  - The nonzero vectors of ℓ^1-norm ≤ 2 are exactly ±e_i, ±2e_i and ±e_i±e_j.
- **Lemma 11.**
  - Γ_j: the exponent of u_i increases exactly when i ≡ j+1 (mod d), and Γ_{dt} = 2^tΓ.
  - The 2-lift structure matches CI's definition of a 2-cover, given simplicity (and no loops; see W5).
  - ε(G∪G) = ε(G)^2.
  - Monotonicity holds.
  - The R-ball isomorphism needs shortest vector > 2R+1: 2R for injectivity, 2R+1 for edges between ball points. This is correct.
  - Interleaving with G(NZ^d), N ≥ 3, gives one BS-convergent sequence of bounded-degree Eulerian graphs, so BBC Thm 1.3 applies.
- **Theorem 12.**
  - Λ×NZ is admissible.
  - The in-degree bookkeeping is correct: vertical in-degree a^{(z)} + 1 − a^{(z+1)}, so the layer in-degree is 3 − a^{(z)} + a^{(z+1)}.
  - ε = tr(T^N) ≤ 2^n ρ^N, which holds for any matrix.
  - Symmetry by global reversal: 6 − (3−a+b) = 3−b+a.
  - Complement symmetry also holds, T(ā,b̄) = T(a,b). This is consistent with sectors p and 19−p agreeing.
- **Collatz–Wielandt** needs no irreducibility. The minimum ratio on the block |b| = 9 bounds ρ(T_9) ≤ ρ(T) from below.
- **Index ≥ 7**: the radius-1 ℓ^1-balls (7 points each) are disjoint.
- **K_9 example**: the quotient is C_9(1,2,3,4) = K_9. It is admissible because ±i, 2i and i±j are all ≢ 0 mod 9.
- **Index-7 lattice**: the quotient is C_7(1,2,3) = K_7, which is admissible.

### Main certificate: own exact program, written without reading the archive's code
- **Graph.**
  - `work/iso.py` builds G(Λ) directly from Λ via φ(x) = x_1 − 3x_2 − 7x_3 mod 19 (φ kills all three generators, index 19).
  - It checks that the graph is simple and that its edge set equals the one in `results/cert/19_3_1_7_0_1.txt`.
  - It enumerates lattice vectors of ℓ^1-norm ≤ 6, giving counts {4: 4, 5: 10, 6: 6}. None has norm ≤ 3, so the shortest vectors have norm 4, as claimed.
  - The same check passes for the other three table lattices. Note that ⟨(17,0,0),(2,1,0),(6,0,1)⟩ has shortest norm 3; it is still admissible.
- **Method** (`work/tvdp.py`): a numpy sweep with per-site counters u_s = a_s + 3 − (#processed in-edges), pruned to the feasible window.
  - The edge order is my own vertex sweep, and I split over the a-bits of the 4 last-touched sites (16 runs).
  - The arithmetic is done modulo 2^61−1 and 2^62−57, both prime (sympy), with CRT in Python.
  - A priori bound: Σ_a T(b,a) ≤ 2^57 and max V = 2^62, so (TV)(b) ≤ 2^119 < p_1 p_2 ≈ 2^123. This is asserted in `finalize.py`.
- **Validation** (`work/test_small.py`): the DP and its split version agree exactly with brute-force T (all 2^21 or 2^24 orientations) on K_7 and C_8(1,2,3). The same run gives:
  - ε(K_7) = T(0,0) = 2640, which matches OEIS A007079;
  - ρ(T)^{1/7} = 4.637694928 for the index-7 lattice (paper: ≈ 4.6377);
  - tr(T^3) = 263023761223680 (paper: 263023761223680).
- **Run** (`run_main.py`): 32 jobs of about 29 s on 4 cores, about 4.5 min wall time. Output of `python3 finalize.py ../ice-z4-vector-19_3_1_7_0_1.u64.gz main19_137 19 4.4617572824`:

```
minV 2488494706376478720 maxV 4611686018427387904 (=2^62)
9  86709 6907216109423827846143381671/3152754558121374 2190851200779.682
10 88757 6907216109423827846143381671/3152754558121374
overall max 6907216109423827846143381671/3152754558121374  sector 9 b 86709
attained at 38 states, sectors [9, 10]
claim^n >= max: True   (claim-1e-10)^n >= max: False
sector 9 min ratio 2190851200774.6123 => rho^(1/n) >= 4.4617572823 (exact check True)
TV(0)/V(0) = T(0,0) = 214460608
```

- All 20 per-sector maxima equal `19_3_1_7_0_1.final.txt` digit for digit, and they lie below program A's upward-rounded values.
- The exact check that every state satisfies TV(b)·den ≤ num·V(b) passed over all 524288 states.
- So 4.4617572824^19 ≥ max > 4.4617572823^19: the bound holds and its rounding is tight.
- ε(C_19(1,3,7)) = 214460608 is confirmed, as T(0,0).

### Other Z^4 table rows: the same program, exact

| Λ | my exact max | 10-decimal bound | sectors | T(0,0) |
|---|---|---|---|---|
| 17_2_1_6 | 1060186647071326176645813840/9007199254740991 | 4.4794334810 ✓ | [8, 9] | 34704624 |
| 17_3_1_5 | 1036064967915953945952847597/9007199254740991 | 4.4733731895 ✓ | [8, 9] | 33283968 |
| 19_3_1_5 | 40028448661094402349425894683/18014398509481984 | 4.4650764007 ✓ | [9, 10] | 221684256 |

- Each maximum equals the archived `*.final.txt`.
- For each row, claim − 10^{-10} fails the exact check, so the rounding is tight.

### Every number in the paper, from its stated fraction (`work/nums.py`)
- Every 10-decimal D in the paper is the least D with D^n ≥ the stated certified bound. Checked exactly:
  - all 7 table rows of Sect. 5;
  - both twisted bounds, float and exact;
  - the third and fourth programs' 4×4, 4×5 and 4×6 fractions;
  - the 4 Z^4 rows.
- **Lower bound.** (A45^12/(A44^12 B212))^{1/24} ≥ 2.5206863629, and 2.5206863^24 ≤ the ratio is True.
- **Section-1 figures.**
  - Las Vergnas, Z^3: (3/4)log 2 + (5/8)log(5/2) = 1.092542, giving 2.98184.
  - Las Vergnas, Z^4: 2(35/8)^{2/3} = 5.349937 < 5.350 ✓.
  - K_9: 3230080^{1/9} = 5.28745 ✓.
  - log ρ(T_{4,5})/20 = 0.9338224 ✓.
  - 0.7% gap (0.696%) ✓ and 0.07% gap (0.068%) ✓.
  - Twisting gains 0.00155 (20 sites) and 4.0·10^{-5} (24 sites) ✓.
- **Program A's 11-decimal value for Z^4** is wrong; see problem 1.

### References (item 3), read via WebFetch/WebSearch
- **Csikvári–Imolay** (EJC 27(3) #P3.25; arXiv 1905.06678):
  - In the published version, Theorem 7 states: for an arbitrary 2-cover H of G, ε_r(G∪G) ≥ ε_r(H). The arXiv version numbers it 1.7.
  - The k-cover version is only Conjecture 6.1 and is not used.
  - The definition of a cover matches the paper's use.
  - The paper's citation "[Thm. 7]" against the EJC reference is correct.
- **Bencs–Borbényi–Csikvári**, arXiv 2409.18012, Thm 1.3:
  - For any BS-convergent sequence of Eulerian graphs, lim (1/v) ln ε(G_n) exists.
  - BS convergence is defined for bounded degree. No simplicity, regularity or connectivity is required.
  - This matches the paper's use.
- **Srimani–Verstraëte–Yang**, arXiv 2611.29726:
  - They evaluate their lower bound (Thm 1.1) as "approximately 4.39007" for the 4D torus family and 2.51675 for cubic tori. They state that the 4D limit is unknown.
  - They conjecture an upper bound of the same form (Conjecture C).
  - The paper's description matches.
- **OEIS A007079**: "Number of labeled regular tournaments with 2n+1 nodes", with a(4) = 3230080 ✓.
- **Isaev–McKay–Zhang** (arXiv 2409.04989):
  - Table 2 gives 4×5 = 0.93382; the estimate is 0.9252 ± 0.0002; Thm 6.3 is the transfer-matrix limit; and 1.0925 is listed for Z^3.
  - The DOI 10.4171/aihpd/207 resolves to the paper at ems.press (search hit).
- **Las Vergnas** (Combinatorica 1990): see "Could not verify" below.

### Zenodo description vs PDF (item 4)
- These match the paper: 2.5206863 ≤ W ≤ 2.5399592517; W_4 ≤ 4.4617572824; the 19-site Λ and its 2^19 states; three programs, two of them exact; three other cross-sections; 70/16 = 4.375; Las Vergnas < 5.350 and W ≤ 2.982; SVY 2.51675.
- The credited names match the bibliography, apart from Horn–Johnson and the OEIS, which are not listed; the list says "includes".
- The Z^4 files listed match the staged files: the vector's md5 eb18a9…, the archive contents equal `arch/ice-z4`, and the n=17 zip.
- Issues: Z1–Z3 above.

---

## What I could not verify
- **Las Vergnas's formula** (Combinatorica 10 (1990)) was not read first-hand.
  - The paper's values follow 2^{d/(2g)}K^{1−d/(g(d−2))} with g = 4. For Z^3 this reproduces the 1.0925 that IMZ list.
  - IMZ's own transcription of (2.1) is garbled in the fetched text and seems to carry an n-independent factor K^{2/(d−2)}, which does not affect the per-vertex constant.
- **Schrijver 1983** and the v2-only references were not re-read in this session: Canals 2602.24051, Chen–Ran 2608.07613, He 2607.28810, the SUPERkelesss repository, Friedland–Peled, Calkin–Wilf, Ciucu, Lundow, Friedland, Pauling and Lieb.
- **Z^3 certificates.**
  - The large Z^3 test vectors (4×6, twisted ⟨(4,0),(2,6)⟩, lower bound) are not local. They exist only as zips on git branch `origin/claude/project-thread-rim03a`, which I did not unpack or rerun.
  - The Z^3 text is v2 verbatim (`diff` against `main-v2.tex` shows only the stated v3 additions), and I checked all its numbers against its own fractions.
  - I found no separate "ice-v2" audit in `math-lab` (no `audits/` entry for ice on main or on that branch). The review comments in the v2 source record AI referees 1–9.
- **Direct count of G(Λ×3Z)**: I verified tr(T^3) = 263023761223680 but did not count the 21-vertex, 84-edge quotient directly. The earlier referee's log reports a matching direct count.
- **Chains of 2-covers in d = 2, 3, 4**: not rerun by me. The earlier referee's log shows ratios 0.18–0.43.
- **"All three programs agree with matrices T_Λ built by enumerating all orientations of small layers."**
  - For program A, the journal records brute-force tests only on 2- and 4-regular layers (its code is degree-generic). I did not find a brute-force test on a 6-regular layer, and I did not compile or run program A.
  - Program B and the referee program record such tests.
- **Zenodo itself.**
  - The Zenodo record was not checked (zenodo.org is not reachable here), nor was the v2 DOI 10.5281/zenodo.25037574.
  - The v2 files named in the description's file list (ice-z3-v2-*.zip) are not in `_zenodo/ice/`. They must be carried over into the new version.
- **Which kernel produced V** for 19_3_1_7 is not certain; see problem 3.

## Comparison with the earlier referee report (read last)
- It agrees with my view of the mathematics and the main certificate.
- It missed problems 1, 2 and 4 above, and it reproduces the "61" count from its own truncated loop.
- Its fix 1 (fibre edges) is in the paper. Its fix 2 is not applied in the archived note (A2).

## Files (`/home/user/referee-v3/work/`)
- `tvdp.py`: exact DP.
- `test_small.py`: brute-force validation.
- `iso.py`: graph-from-lattice check.
- `run_main.py`, `finalize.py`: exact certificate.
- `main19_137.*`, `r17_*`, `r19_135.*`: residues and logs.
- `nums.py`: all number checks.
- `z2check.py`: the 133 admissible Z^2 quotients.
- `plan*.py`: edge-order planning.
- `tex/`: compile.
- CPU used: about 25 core-minutes.
