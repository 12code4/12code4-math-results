# Referee report 2 (final read) on paper/draft.tex — 2026-12-04

Fresh adversarial read by a second AI referee, written without relying on notes/referee-2026-12-04.md. The read covered draft.tex (305 lines), the code that produced its numbers, results/*.md and JOURNAL Entries 3–5. Light reruns were done in the scratchpad: 1 thread, < 1 GB, under 2 min each. No human has refereed this.

## Verdict: MINOR FIXES

**Mathematics.** No gap found in the mathematics.
- Each of the following is correct as written:
  - Lemma 2.1 and Theorem 2.2 (history-dependent Weitz identity, kill rule at index 0 = σ_i pinning);
  - Lemma 2.3 (restriction into T⁺(v));
  - Lemma 3.1 (gradient formula and Hölder step);
  - Lemma 3.2 (two-value reduction, including g″ and the d − 1 bound on j);
  - Theorem 4.1 (constants K, θ^{(ℓ−1)/q} and C; frozen/unfrozen bookkeeping; monotonicity in λ);
  - Lemma 5.1 and Corollary 5.2 (no transitions into roots, so root rows are excluded);
  - Lemma 5.3 (memory ≥ 2, kills only at stored v_i with stored v_{i−1}).
- The paper's SSM definition uses dist_G. Since dist_G ≥ dist_𝕃, it is at least as strong as the lattice-distance form that DSVW use.

**Code.** The code does what the paper says:
- the kill direction (rank(exit) < rank(new) kills);
- rank strings, including Z² "201" in pt_kill_w.c, which equals the paper's ranks (right, straight, left) = (1, 2, 0);
- root kills are never applied;
- trimming: the PT rule in pt_kill_w.c is implemented as "pop oldest while steps + dist > k", which is equivalent by monotonicity;
- deg = number of accepted steps with multiplicity;
- P_d are rounded up (ceil) and the families are checked with outward-rounded intervals;
- the final check is an exact u128 check of 2^20·P·(Mx) ≤ (2^20 − 1)·2^40·x on all states, roots included, which is a superset of what is needed.

**Reruns.** I reproduced the honeycomb and triangular certificates and the Table 2 P values (see the table below).

**What needs fixing.** The problems are factual slips in descriptive text, credit and wording, and none affects a theorem:
- one wrong explanation (honeycomb state count);
- one ratio taken from the other program;
- one false "best of 120" claim;
- a few loose statements about checks and prior work.

## Issues (most serious first)

1. **Table 1 caption, line 85: the explanation is wrong.**
   - The caption says the honeycomb automaton "includes states not reachable from the roots". It does not. I rebuilt it (pt_lattice_w.c, honeycomb.lat, KILL_RANK=01) and found:
     - All 11,915,750 states (K = 30) and all 470,072 states (K = 24) are reachable from the **two** roots, one per sublattice. Neither root has an incoming edge.
     - Each root alone reaches 9,037,594 states (K = 30) and 355,567 (K = 24). These are exactly the second program's counts.
   - The second program (planar_free.c / planar_w.c) builds from one root only. Its honeycomb certificate therefore covers walks from one sublattice. The other sublattice follows by the 180° rotation, which swaps the sublattices and preserves the counter-clockwise rule. This is not stated anywhere.
   - Fix: replace the caption parenthesis with "(on the honeycomb lattice there are two root states, one per sublattice; the second program builds from one root, 9,037,594 states, and covers the other sublattice by the 180° rotation)".
   - The same wrong explanation was in the lab notes of an earlier round; it has since been corrected there.

2. **Line 274: the honeycomb max ratio does not belong to Table 2's P values.**
   - The paper's 0.99995 is the second program's ratio (0.999952889), which used its own larger P = 599335260039.
   - With the P values printed in Table 2, the ratio is **0.99994** (0.999941638, recorded, and reproduced by me).
   - Z² 0.99975 and triangular 0.99960 are program-1 values, so the honeycomb entry is inconsistent with the other two.
   - Fix: write 0.99994, or give both programs' ratios.

3. **Line 243: "This was the best of all 120 rank strings at small memory" is false as recorded.**
   - results/planar-weighted-ssm-2026-12-04.md (K = 10) has 01432/23410 at 3.3611 and 03421/12430 at 3.3614. Lower is better, so 03421 was second, by 3·10⁻⁴.
   - Fix: "one of the two best of all 120 rank strings at K = 10 (unweighted growth 3.3614 against 3.3611 for 01432)". Alternatively, give the actual reason it was chosen.

4. **Line 277: "within 0.03% and 0.07%" leaves out Z².**
   - Three thresholds are listed. The gaps are Z² 2.55 vs 2.5524 = 0.094%, honeycomb 0.026%, triangular 0.071%.
   - Fix: "within 0.09%, 0.03% and 0.07%".

5. **Line 274: the brute-force validation is attributed to both programs, which overstates it.**
   - Program 1 (pt_lattice_w.c) checked honeycomb only for n ≤ 14 and triangular for n ≤ 11.
   - The second program matched brute force for honeycomb n ≤ 29 at K = 30, not 30, and for triangular n ≤ 14.
   - On Z², both programs checked n ≤ 16.
   - Fix: give the ranges per program.

6. **Line 283 (Remark 2, Z³): "below what the plain connective-constant route already gives" depends on an unpublished bound.**
   - The published plain value is SSŠY's 0.822, and 0.8246 is *above* it.
   - The comparison only holds against the lab's own μ(Z³) ≤ 4.72341, which gives 0.8262 and is not published or cited.
   - Fix: cite that bound properly, or say "slightly above the published 0.822 [SSŠY], so no real gain". Dropping the sentence also works.

7. **SSŠY numbering (lines 64, 154, 241, 253, 277).**
   - The bibliography cites the PTRF version. The lab's own literature note (lit-weighted-ssm) records that arXiv Lemma 4.1 is **Lemma 4** in PTRF, with its proof in App. C.2.
   - App. A is in the PTRF version.
   - "Thm. 1.1" is unconfirmed for PTRF; it is probably "Theorem 1".
   - Fix: number everything by one version, e.g. "[SSŠY, Lemma 4] (Lemma 4.1 in arXiv:1410.2595)".

8. **Line 284 (Remark 3) does not support its own conclusion.**
   - VVY's Theorem 1 is for fixed homogeneous orderings σ; the lab note records that whether it covers turn-relative orderings was not checked.
   - The paper's trees use history-dependent orderings, so "the limits of the method are those of the tree" is not what VVY show.
   - Fix: "VVY showed that for Weitz trees of Z² with fixed homogeneous orderings SSM fails for λ > 3.4; whether a similar barrier holds for history-dependent orders is open."

9. **Credit and novelty (abstract line 36; intro lines 64–68).**
   - On Z² the tree is exactly SSŠY's App. A tree (straight > right > left relative to the last step). Finite-memory branching matrices with a Perron root for pruned trees already appear in SSŠY App. A and in WYZ.
   - The abstract's "which prunes the tree well beyond Weitz's original construction" reads as the paper's own contribution. "We change both parts" (line 64) is not true of the Z² tree.
   - Fix: say that the Z² rule is SSŠY's, and that the new rules are the honeycomb and triangular ones. Name the new ingredients precisely:
     - per-node ℓ_q factors at integer arity, combined in a weighted spectral criterion;
     - a fully rigorous proof of the history-dependent identity, including the root-order point;
     - exact integer certificates in place of float Perron roots.

10. **Terminology: "free walk" is used for nodes of T⁺(v).**
    - "Free walk" is defined relative to (G, Λ), at line 104.
    - Lines 173 ("For a free walk w"), 201 ("a map Σ from free walks to Q", "for every free walk w"), 207, 210 and 233 apply it to nodes of T⁺(v), v ∈ V(𝕃). That is what the proofs need.
    - Fix: say "node of T⁺(v)" in those places.
    - Also line 126: "it is an infinite, locally finite rooted tree". "Infinite" is not needed and not proved for a general rule; drop it.

11. **Corollary 5.2 proof, line 221: the constant and ℓ = 0.**
    - The proof shows the bound for ℓ ≥ 1 only and leaves C implicit.
    - Fix: state C = max{1, α(Δ)·Δ·θ⁻¹·max x/min x}.
    - Also say α(0) = 0 (Ψ_0 ≡ 0), so degree-0 non-root rows are trivial. The code uses P_0 = 0, and Table 2 starts at P_1.

12. **Line 277: "limited by the 15 GB of memory" is only true for Z².**
    - Triangular K = 18 (72.6M states) was built and not evaluated.
    - Honeycomb K = 30 is about 12M states, far below the memory limit.
    - Fix: "limited by memory on Z² and by time on the other two".

13. **Line 277: the Z² float λ* = 2.5524 is described as "optimised over q".**
    - It is recorded only at q = 1.6118. The q optimum was measured at k = 16 and 20 and found to be 1.6118–1.6124.
    - Fix: say "at q = 1.6118".

14. **Line 52, DSVW.**
    - DSVW give O(n log n) mixing of single-site Glauber dynamics from SSM for *monotone* systems; general systems get block dynamics.
    - Fix: add "(the hard-core model on the bipartite Z^d is monotone)".

15. **Bibliography (lines 291–302).**
    - Confirmed now:
      - RSTVY: PTRF **156**(1) (2013) 75–99, from the Springer page. paper/README.md still says "unconfirmed" and should be updated.
      - BCGRT: CPC **28**(1) (2019) 1–22. Add volume and pages.
      - PT: EJC 7 (2000) R21.
      - DSVW: RSA 24 (2004) 461–479.
    - Already confirmed in the lab notes: SSŠY PTRF 168 (2017) 153–197; VVY SIDMA 29 (2015) 1895–1915.
    - Unconfirmed by me, but they look right from memory: Baxter J. Phys. A 13 (1980) L61–L70; DCS Ann. Math. 175 (2012) 1653–1665; vdBS SPA 49 (1994) 179–197; Weitz STOC 2006 140–149.
    - WYZ ISIT 2014: pages not obtained. arXiv 1401.4831 is fine.
    - `\bibitem{SSY}` (line 297) is never cited. Cite it (the asinh√ message / earlier Weitz-tree bound 2.5384) or remove it.

16. **Smaller wording points.**
    - Line 52: "exactly critical at (11+5√5)/2 by Baxter". Baxter's solution is exact but not a rigorous proof of the transition. Prefer "Baxter's exact solution locates the transition at …".
    - Line 68: "contracts the ℓ_q-norm … by a factor α(d)". It is the q-th power: ‖·‖_q^q contracts by α(d).
    - Line 68: "SSŠY bound α(d) uniformly by its supremum over real d". More precisely: by sup over real d of the diagonal quantity ξ_q(d), which equals 1/Δ_c(λ) at their q.
    - Line 195 (remark): "at most C′ρ(M)^k nodes" needs ρ(M)+δ, or an integer certificate for M, if M is reducible.
    - Lines 36 and 54: the paper is computer-assisted. Consider saying "computer-assisted proof" in the abstract and next to Theorem A.
    - Line 227: "the class of its first vertex". Program 1 stores the class of the *current* vertex. Either works; say "together with the orbit class of one of its vertices".

17. **Reproducibility for a public preprint (line 288: "available from the author").**
    - For a computer-assisted proof, deposit the code, the exact commands, the P values and the certificate vectors in a public archive.
    - Note that pt_lattice_w.c reads `../saw/src/lattices/*.lat`. The headers of pt_kill_w.c and pt_auto_w.c still give pt_auto.c's build line.

18. **LaTeX: nothing found that would stop compilation.**
    - All `\ref`/`\cite` keys exist.
    - Every custom macro is defined: `\Z \R \LL \T \A \eps \dist \asinh`. `\A` is unused.
    - `\Delta'^{\Delta'}` is fine.
    - The UTF-8 "ö" works with any LaTeX from 2018 on.
    - Unused labels and the uncited `SSY` entry are harmless.

## Numbers checked

| Paper item (line) | Paper | Record / my rerun | Status |
|---|---|---|---|
| Z² states k=26 (80) | 93,605,397 | z2-weighted-ssm; indep 93,605,397 | OK |
| hc states K=30 (81) | 11,915,750 | rerun: 11,915,750, all reachable from 2 roots; 9,037,594 per root | number OK, caption wrong (#1) |
| tri states K=16 (82) | 9,070,213 | rerun 9,070,213; indep same | OK |
| q, λ (80–82) | 8059/5000, 51/20; 14201/10000, 1031/200; 4297/2500, 1443/1000 | results files | OK |
| Z² P_1..P_3 (261) | 424009119343, 452308086358, 452366100622 | rerun xi_bounds P_1 = 424009119343; ξ(2), ξ(3) bounds 452217642829, 452275645492, inflated ×(1+2e-4) to the table values; sym_check record PASS | OK |
| hc P_1, P_2 (262) | 599317316963, 599329303310 | rerun xi_bounds P_1 exact; rerun sym_check j=1 at 599329303310: PASS, 861,244 boxes, best 0.5450735 | OK |
| tri P_1..P_5 (263) | 298891356677, 328418935448, 334489580206 ×3 | rerun xi_bounds P_1 exact; ξ(2) 328412367200 × (1+2e-5) → 328418935448; ξ(3) 334482890548 × (1+2e-5) → 334489580206 | OK (sym_check j=1..4 not rerun, 14 min; recorded PASS) |
| Z² max ratio (274) | 0.99975 | 0.9997511 (prog 1), 0.99975085 (prog 2) | OK (not rerun: 5 GB) |
| hc max ratio (274) | 0.99995 | rerun prog 1 with Table 2 P: 0.999941638 PASS; prog 2 (other P): 0.999952889 | **fix → 0.99994** (#2) |
| tri max ratio (274) | 0.99960 | rerun prog 1: 0.999598885 PASS | OK |
| degree bounds (248) | ≤3 / ≤2 / ≤5 | histograms: only roots have deg 4 / 3 / 6, no in-edges | OK |
| float λ* (277) | 2.5524, 5.1563, 1.4440 | 2.5524 (q 1.6118), 5.15632, 1.44403 | OK (#13 wording) |
| gaps (277) | 0.03%, 0.07% | 0.094%, 0.026%, 0.071% | **fix** (#4) |
| unweighted growth (277) | 2.43361, 1.83447, 3.29485 | 2.4336054428 (prog 1), 1.8344654502 and 3.2948492261 (prog 2 only) | OK, rounded up |
| λ_c of those (277) | 2.5285, 5.0835, 1.4348 | recomputed 2.52850, 5.08352, 1.43485 | OK |
| prior bounds (52, 80–82) | 2.538, 4.976, 0.961, 2.3882, 2.48, 5.3506, 3.796 | λ_c(√(2+√2)) = 4.97690; λ_c(2.42928) = 2.5380; lit notes; BCGRT abstract | OK |
| SSŠY App. A growth (64) | 2.429 | lit-weighted note (L = 30) | OK |
| brute-force ranges (274) | 16 / 30 / 14 | prog 1: 16 / 14 / 11; prog 2: 16 / 29 (a_n = c_n) / 14 | **fix** (#5) |
| Z³ remark (283) | 0.8246 | planar-weighted record 0.8246; published 0.822 | wording (#6) |
| triangular rule (243) | best of 120 | second best at K = 10 | **fix** (#3) |

Reruns (scratchpad referee2/, not committed):
- pt_lattice_w.c honeycomb K = 24 and 30 and triangular K = 16, plus w_check.c WCERT with the Table 2 P: 53 s and 34 s, 1 thread;
- xi_bounds.py for all three (λ, q);
- sym_check.py for honeycomb, 2 min;
- a reachability count per root on the dumps.
