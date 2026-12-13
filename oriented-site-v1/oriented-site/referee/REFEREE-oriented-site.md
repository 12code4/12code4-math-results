# Referee report: oriented site percolation, p_c ≥ 45781/2^16 (paper draft of 2026-12-13)

Referee: fresh adversarial AI referee (Claude), 2026-12-13. Paper: `problems/oriented-percolation/paper/main.tex` and `main.pdf` (the PDF is in sync with the source: same build time, no undefined references). Scratch code: `lab/reports/recheck-2026-12-13/referee-oriented-site/` (`geo_brute.py`, `spot.py`, `full18.py`, `prog1_small.py`). No k = 22 full rerun was made, as asked. Total compute was under 1 core-minute.

## Verdict: HOLDS WITH FIXES

The main theorem, p_c ≥ 45781/2^16 = 0.6985626…, survives every attack I tried. Lemma 2.1, Proposition 3.1, Lemma 4.1 and Lemma 4.2 are correct as written, apart from trivial gaps [proved, referee check]. The certificate checked by `check2/` is exactly the inequality the proof needs [verified, see §4].

The required fixes are in Remark 5.1, the introduction and the bibliography, plus one reproducibility gap (the state encoding is not stated in the paper). None of them touches the proof.

## 1. Lemma 2.1 (domination): correct [proved]

- The neighbour bookkeeping is right. y_j = r+1−2j has neighbours r−2(j−1) (bit b_{j−1}, with b_{−1} = 0 because r = max C_t) and r−2j (bit b_j, with b_j = 1 for j ≥ k). Then Φ(C_t) ∩ (−∞, r+1] gives exactly {y_j : c_j = 1}, and C_{t+1} = Φ(C_t) ∪ {r_{t+1} − 2i : i ≥ k}.
- Part (a): the positions y_j are F_t-measurable and ω(·, t+1) is independent of F_t, so given F_t the c_j are independent Bernoulli(p e_j). This is fine.
- Gap (minor). J_t = ∞ on a null event (all c_j = 0). The proof never defines (r_{t+1}, s_{t+1}) there.
  - **Fix:** "on the null event {J_t = ∞} set r_{t+1} = r_t − 1, s_{t+1} = (1, …, 1)". Then (b) still holds, because Φ(C_t) = ∅ there, and (a) is unaffected.
- My coupling cross-check is indirect. The check2 Monte Carlo found 0 violations, and my geometric brute force (§4), which builds C_t as an explicit set of positions, reproduces the chain's one-step law exactly.

## 2. Proposition 3.1 (negative drift ⇒ θ = 0): correct [proved]

- **Increments.** These are unbounded (J is unbounded), but E[X_u² | F_u] ≤ 2 sup_s E_s[(2J+1)²] + 2C² < ∞, uniformly in u, because P_s(J ≥ j) ≤ (1−p)^{j−k}. Bounded second moments are all that Step 1 uses. The bound on |Th| ≤ sup E|Δ| + ‖h‖ is right.
- **Step 1.** Y_n = Σ_{u<n} X_u/(u+1) is adapted to (F_n), since X_u is F_{u+1}-measurable. Its increments are orthogonal and E Y_n² ≤ K π²/6. So the L²-bounded martingale converges a.s.
  - Kronecker's lemma applies with b_u = u+1 ↑ ∞ and gives t^{−1} Σ_{u<t} X_u → 0. The hypotheses are met.
- **Step 2.** The telescoping is right: r_t − r_0 = M_t + Σ(Th − h)(s_u) + h(s_0) − h(s_t) ≤ M_t − εt + 2‖h‖. This gives limsup r_t/t ≤ −ε, and then limsup R_t/t ≤ −ε because R_t ≤ r_t.
- **Step 3.** The reflection x ↦ −x preserves L (x + t even) and both edge directions. ω' has the law of ω, and ξ^+(ω) = −ξ^−(ω'). The event {limsup R_t/t ≤ −ε} depends only on the law of the process, so liminf ℓ_t/t ≥ ε a.s.
- **Step 4.** ξ^{0} ⊆ ξ^− ∩ ξ^+, so on survival ℓ_t ≤ R_t for every t. This contradicts R_t ≤ −εt/2 < εt/2 ≤ ℓ_t for large t.
  - Nit: write t ≥ max(t_0, 1), because the strict inequality fails at t = 0.
- **Dying processes / absorbing states.** The window chain has no absorbing state: r_t is always finite and J is finite a.s. ξ^− a.s. never dies (it starts from infinitely many sites). The convention R_t = −∞ with max ∅ = −∞ and min ∅ = +∞ covers it anyway, and the dying of ξ^{0} is the conclusion, not an obstacle.
- **"In particular p ≤ p_c".** This is immediate from the paper's definition p_c = sup{p : θ(p) = 0}. No monotonicity is needed (see §5).

## 3. Lemmas 4.1 and 4.2: correct [proved]

- **Lemma 4.1.** The conditioning event has positive probability (0 < p < 1). Given c_j = 1, s' = (c_{j+1}, …, c_{j+k−1}) is independent of c_0, …, c_j, with law μ_{M_j}, because c_{j+i} ~ Bernoulli(p e_{j+i}).
  - For j ≥ k, the c_j are i.i.d. Bernoulli(p) and independent of the conditioning, so R'_j is constant in j and solves R' = pG(full) + (1−p)(R' − 2). This gives R' = G(full) − 2(1−p)/p.
  - Starting at j = k is required, and the remark after the lemma is right: e_k = max(b_{k−1}, 1) = 1, while e_{k−1} can be 0 (for k ≥ 3).
- **Butterfly.** This is the standard multilinear (zeta-type) transform. The in-place update is safe because F(x∖{i}) is not touched during pass i.
- **Lemma 4.2.** The weights a, b ≥ 0 make each update monotone in its inputs, and the ceiling only raises the value. The constant 2b·2^S/a is subtracted after rounding down, the −2^{S+1} steps are exact, and 2^S h is exact. By induction every computed integer is ≥ 2^S × its exact value, and ε = −2^{−S} max D̄. Correct.
- **Denominator.** The claim a N^{2k−1} 2^σ is right: k−1 butterfly divisions, then a from R*, then k recursion steps.

## 4. Is the checked certificate the inequality the proof needs? Yes [verified]

I read `check2/fastcheck.py` and `check2/exactref.py` against the paper:

- **Encoding.** In `masks()`, W has bit 0 = b_0 = 1, bit i = b_i (bit i−1 of the state index), and ones at bits k … 2k+1. Dv = W | W≪1 then has bit j = e_j (with b_{−1} = 0), and M_j = (Dv ≫ (j+1)) & (2^{k−1} − 1) has bit i−1 = e_{j+i}. This matches the paper's definitions.
- **Arithmetic.** The tail R*, the recursion order (j = k−1 down to 0), the ceil/floor directions, and D = 2^S + R_0 − H·2^{S−σ} all match Lemmas 4.1 and 4.2.
- **Overflow.** It is asserted before each a·x + b·y (|x| < 2^46).
- **Applicability.** The check covers all 2^{k−1} states, reachable or not, which is what Proposition 3.1 requires. Any integer h is admissible, so the index convention only has to be self-consistent, and it is.

Independent tests (referee's own code, written from the paper's definitions; it does not use check2's formulas):

1. **`geo_brute.py`** computes Th(s) from geometry. It builds C_t as an explicit set of integers, decides each candidate site's occupancy from its two neighbours, sums over J explicitly up to 400, and uses no closed-form tail. Over 1016 (k, p, h, s) cases with k = 2…8, it agrees with check2's exact rational algorithm to a maximum relative error of 1.0e−15. Check2's directed-rounding bracket contains the brute value in 1016/1016 cases [verified].
2. **`prog1_small.py`**: the first program's `certify()` returns a valid upper bound in 35/35 random cases, k = 2…8 [verified].
3. **`full18.py`** is my own float implementation of Lemma 4.1, run on all 131072 states of the k = 18 certificate.
   - Max D = −4.2774112636e−4 at state 65633, the same state and value as check2's exact maximum.
   - Every state lies inside check2's rigorous bracket.
   - The geometric brute force agrees on 40 random states to 2e−15 [verified].
4. **`spot.py`** on the k = 22 certificate (SHA-256 a5ab39c8…c93e, matches the paper), geometric definition, selected states only:
   - The five argmax states 655392, 917536, 1441824, 1703968 and 1966112 all give Th − h = −4.4519278031e−4, matching the paper's exact −4.45192780e−4.
   - Eight further states (0, all-ones, six random) are all below this [verified at those states only; the max over all 2^21 states rests on check2, which I did not rerun].
5. **Arithmetic of the bound.** −122373656·2^−38 = −4.4519277e−4 ≤ −4.45e−4, so the theorem's ε = 4.45·10^−4 is justified by the second program. The first program's −456·2^−20 = −4.35e−4 alone would not give 4.45e−4. The paper states this correctly.

## 5. Monotonicity in p

- Not needed for the theorem. With p_c := sup{p : θ(p) = 0}, θ(p) = 0 gives p ≤ p_c directly.
- Recommended for readers who use p_c = inf{p : θ(p) > 0}: add one sentence. Couple all p through uniforms, with ω_p(x,t) = 1[U(x,t) < p]. Φ is monotone in the set of open sites, so θ is nondecreasing, the two definitions agree, and θ = 0 on [0, 45781/2^16] [proved, standard].

## 6. Remark 5.1 (≈ 0.701): labelled heuristic, but the conclusion is unsupported. FIX

- **Label.** The remark does say "(heuristic only)".
- **The geometric fit is a poor model.** The difference ratios of Table 1 rise steadily: 0.594, 0.658, 0.707, 0.746, 0.774, 0.798, 0.817, 0.833. That indicates slower-than-geometric convergence, so the geometric extrapolation (0.7016) systematically underestimates the limit.
- **A power law fits.** A 3-parameter fit p*(k) = p∞ − C k^{−γ} on the last 3 to 6 points gives γ ≈ 0.80 and p∞ ≈ 0.7059–0.7062, which matches the series estimate 0.70548522(4) [heuristic, referee fit].
- **Literature.** Belitsky–Ritchie state, for the bond version, that the window thresholds increase to p_c [literature, from the arXiv text of math/0412348 as summarised by a fetch tool; not read line by line].
- **Fix.** Delete "so larger windows alone are not expected to bring this method close to p_c". Either drop the remark, or give both extrapolations (geometric 0.7016, power law ≈ 0.706) and say the convergence looks algebraic.
- **Same claim in the journal.** JOURNAL Entry 2 §2.5 ("the finite-window chain alone will not reach p_c") makes the same claim. Correct it there with a new dated journal entry; do not edit the old entry.

## 7. Issues and fixes (by location)

| # | Location | Issue | Fix |
|---|---|---|---|
| 1 | Remark 5.1 | Conclusion contradicted by a power-law fit (≈ 0.706) and by Belitsky–Ritchie's convergence statement | Remove the clause, or state both fits (§6) |
| 2 | Intro, upper bound | Liggett's 3/4 is not the best known site upper bound. Holmes–Salisbury (arXiv:1105.5201) give p_c^site ∈ [0.6882, 0.7491], with 0.7491 credited to Balister–Bollobás–Stacey, *Random Structures Algorithms* 5 (1994) 573–589 [literature, secondary] | Cite BBS94 for 0.7491 (after reading it), or write "≤ 3/4 [Lig95]; see also [BBS94]" |
| 3 | Intro + %CHECK on Couronné's method | Couronné's method is domination by multitype Galton–Watson trees (arXiv abstract), not a right-edge chain. The text is fine; the CHECK note's guess is wrong | Delete that CHECK. Optionally write "by a computer-assisted comparison with multitype Galton–Watson trees" |
| 4 | §5.3 data | The paper never says how a state maps to an index of the vector n, so the certificate cannot be checked from the paper alone | Add: "state s = (b_1, …, b_{k−1}) has index Σ b_i 2^{i−1}; the archive keys are H, k, a, m, scale_bits" |
| 5 | Lemma 2.1 proof | J_t = ∞ (null event) is not handled | One clause (§1) |
| 6 | Prop. 3.1 Step 4 | Strict inequality fails at t = 0 | t ≥ max(t_0, 1) |
| 7 | §1 or §2 | Monotonicity of θ in p is not stated | One sentence (§5) |
| 8 | Abstract | "checked in exact arithmetic by two … programs" overstates the first program | "checked rigorously in integer arithmetic with directed rounding by two independently written programs, one of which also computes the exact rational maximum" |
| 9 | Intro, 0.7055 | Fine, but give the actual estimate | "p_c ≈ 0.70548522(4) [Jen99]" |
| 10 | Bibliography | See the table: Cou incomplete, issue numbers missing | Use the corrected entries below |
| 11 | Intro, 0.6967 | Verified in arXiv v1 only; the published J. Stat. Phys. version was not readable here | Check the published table before submission |

## 8. Citation table

| Key | Status | Details |
|---|---|---|
| Cou | **corrected** | Olivier Couronné, *An update on lower bounds for the critical values of oriented percolation models*, J. Stat. Phys. **192** (2025), no. 6, Paper No. 84 (published 11 June 2025, DOI 10.1007/s10955-025-03466-1, per Crossref); arXiv:2308.11259 (v1, 22 Aug 2023). arXiv v1 table: site ≥ 0.6967, bond ≥ 0.636893, previous site 0.6882 [GWS], previous bond 0.63328 [BR]; numerical estimate 0.7055 credited to Wang et al. (Phys. Rev. E). Method: multitype Galton–Watson domination. [literature] |
| BR06 | **verified** | V. Belitsky and T. L. Ritchie (Vladimir Belitsky, Thomas Logan Ritchie per Couronné's bibliography), *Improved lower bounds for the critical probability of oriented bond percolation in two dimensions*, J. Stat. Phys. **122**(2) (2006) 279–302, DOI 10.1007/s10955-005-8022-x; arXiv:math/0412348. Bond only: rigorous p_c ≥ 0.63328 (window i ≤ 9), Monte Carlo ≈ 0.6445. Add the issue number (2). [literature] |
| GWS80 | **verified (bibliographic); site value verified secondarily** | L. Gray, J. C. Wierman, R. T. Smythe, *Lower bounds for the critical probability in percolation models with oriented bonds*, J. Appl. Probab. **17**(4) (1980) 979–986, DOI 10.2307/3213207 (Cambridge page). The abstract is paywalled and gives no numbers. Two independent secondary sources credit the **site** bound 0.6882 to it: Couronné's table, and Holmes–Salisbury arXiv:1105.5201 §2.1. Not read first-hand. [literature] |
| Dur84 | **verified** | R. Durrett, *Oriented percolation in two dimensions*, Ann. Probab. **12**(4) (1984) 999–1040 (Couronné's bibliography; Utah Ann. Probab. index 12/4/999_1040). The "θ > 0 iff α > 0" statement is the standard one; not re-read here. |
| Lig95 | **verified** | T. M. Liggett, *Survival of discrete time growth models, with applications to oriented percolation*, Ann. Appl. Probab. **5**(3) (1995) 613–636 (Liggett's publication list #66; Gomes–Pereira–Sanchis arXiv:2106.10388, which credits Liggett with p_c^s ≤ 3/4). MaRDI lists 1996 as a print date; 1995 is the volume year. The 3/4 site bound comes from a secondary source only. [literature] |
| Jen99 | **verified** | I. Jensen, *Low-density series expansions for directed percolation: I. A new efficient algorithm with applications to the square lattice*, J. Phys. A **32**(28) (1999) 5233–5249, DOI 10.1088/0305-4470/32/28/304, arXiv:cond-mat/9906036. Site p_c = 0.70548522(4), bond 0.644700185(5). Add the issue number (28). [literature] |
| BBS94 (not cited) | candidate | P. Balister, B. Bollobás, A. Stacey, *Improved upper bounds for the critical probability of oriented percolation in two dimensions*, Random Structures Algorithms **5** (1994) 573–589. Holmes–Salisbury credit it with site ≤ 0.7491. Not read. |

## 9. Is anything newer than Couronné above 0.6985626?

No. Standard and extended searches ("oriented/directed site percolation" lower bound critical probability, 2024–2026) found nothing for the site model beyond Couronné's 0.6967 [literature search, 2026-12-13; absence of evidence only]. The hits were unrelated: Catalan percolation, enhancement papers, and an unrefereed web page claiming a non-oriented site bound of 0.5567. The bond lower bound is an active race (journal Entry 1) and is not relevant to the site claim.

## 10. What a human referee should read

1. §2.2 and the proof of Lemma 2.1 (one page): the neighbour bookkeeping and why C_{t+1} ⊇ Φ(C_t).
2. Proposition 3.1 (one page): standard martingale strong law plus reflection; check Step 4.
3. Lemma 4.1 and the j = k remark.
4. `check2/fastcheck.py`, `masks()` and `bound()` (~60 lines): this is the code the theorem rests on. Check the bit encoding against §2.2 and the rounding directions against Lemma 4.2.
5. Optionally, `lab/reports/recheck-2026-12-13/referee-oriented-site/geo_brute.py` (60 lines), which checks the algorithm against the definition by geometry, independently.
6. Before any submission: read Couronné's published version, GWS80 (for the site value), and BBS94 if cited.
