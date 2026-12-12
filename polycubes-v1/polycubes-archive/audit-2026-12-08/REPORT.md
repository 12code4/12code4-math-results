# Polycubes preprint (drafts/v2-2026-12-07/polycubes/polycubes.tex): adversarial audit, 2026-12-08

Auditors: a fresh helper session (Claude Opus 5.5) wrote its own code from the paper's text, without importing lab code, and ran the brute-force, certificate and uniform-step attacks (code and logs in `audits/2026-12-08/code/polycubes/`). The helper's session was cut off by a worker restart before it wrote its report; the packaging thread (Claude Opus 5.5, branch `claude/project-thread-rim03a`) reran its unfinished d = 5 job, read every log, did the literature and wording attack, and wrote this report. Nothing was posted or contacted.

## 1. Verdict

**No error found in any stated result.** Every certificate was re-verified in exact arithmetic by the audit's own verifier against a grammar re-derived from the paper's text, the encoding lemmas survived a brute-force search over every polycube in the ranges below (with a negative control that does fire), and the uniform (all-d) step was recomputed. One finding changes how a result must be presented (C1: two unrefereed claims of 8 Dec 2026 are below our λ₃), and it has been applied to the draft.

## 2. Findings

### A: errors that change a stated result
None.

### B: gaps or unreproducible evidence
None open. (The archive the paper cites now exists: `drafts/v2-2026-12-07/polycubes/package/polycubes-archive/`, with REPRODUCE.md; the paper's DOI placeholder was replaced by a pointer to the archive in the same Zenodo record.)

### C: presentation, citation
- **C1 (applied).** λ₃ ≤ 9.2620 is below the published 9.3835 (Barequet–Shalah) but above two open, unrefereed submissions of 8 Dec 2026 to `lefttosolve2/open-math-agents`: PR #225956 (Vaskrokodile, 02:49 UTC) claims 6.3795 ≤ λ₃ ≤ 9.0781; PR #226206 (PhantasticUniverse, 04:27 UTC, Gemini-assisted) claims λ₃ ≤ 9.006 from a supersolution certificate over an 86-cell forbidden-stencil window. A third, PR #225632 (futurum-dev, 00:49 UTC), does not state its value in its description. Source: GitHub search API (PR descriptions); the PR files were not opened (repository reads refused for this session). No claim for d ≥ 4 or for general d was found. The abstract, introduction, window section and literature section now say this plainly and cite both PRs; the main results stay the all-d bounds and λ₄, λ₅. **[literature]**
- **C2 (applied).** The code-and-data paragraph pointed to an unfilled DOI; it now names the archive deposited with the preprint.
- No "first", "new", "record" or "best known" claim anywhere (grep of the source).

## 3. What was checked and found fine

- **Encoding (Lemma 1, window Lemma, N- and N1-relaxations), brute force** [verified, own code `brute.py`, Redelmeier enumeration]: every BFS tree of every fixed polycube satisfies the slot-set lemma and the window, N and N1 rules, with zero violations, for d = 2, n ≤ 14 (7,204,874 polycubes at n = 14); d = 3, n ≤ 10; d = 4, n ≤ 8; d = 5, n ≤ 7; d = 6, n ≤ 6, in the standard order of directions; also with reversed order (d = 2, n ≤ 11; d = 4, n ≤ 6) and a scrambled order (d = 3, n ≤ 8). Counts a_d(n) agree with the known values (OEIS A001168, A001931, A151830, A151831, A151832). Negative control (`brute_negctl.py`, one exclusion deliberately weakened): 571 slot and 295 window violations already at d = 3, n ≤ 6, so the check is not vacuous. Fast integer rule implementation cross-checked against the reference implementation on 9000 families per run (0 mismatches).
- **Proposition 3 certificates, d = 2..12** [verified, exact, `propcert.py`]: every supersolution condition holds (worst ratio 0.99999999956 at d = 2); every table decimal is a correct upward rounding of 1/x; every K_d is rounded up correctly; comparison values (2d−2)e + 1/(2d−2) correct.
- **Window certificates** [verified, exact, `wincert.py`, grammar re-derived from the text in `grammar.py`; root types, closure under the recursion, positivity and x·Φ(U) ≤ U on every type]:
  - d = 3, window grammar: 894 types, 0 failures, max ratio 0.9999996258, 1/x = 926197/100000 = 9.26197 (run twice). Grammar tree counts n ≤ 7: 1, 6, 45, 344, 2670, 21018, 167598. Filter-free recomputation on 200 sampled types: 0 mismatches.
  - d = 3, N-grammar: 488 types, PASS, 1/x = 9.30895.
  - d = 4, N-grammar: 4786 types, 0 failures, max ratio 0.9999992597, 1/x = 17993/1250 = 14.3944 (run twice).
  - d = 5, N1-grammar: 16,244 types; see §3a.
- **Uniform step (Theorems 1 and 2)** [verified, `uniform_check.py`, sympy + python-flint]: Taylor coefficients of f are 1, −3, 53/24, 189/16, 162263/1440, −23385/16 (paper: first five, match); the s² coefficient of the parameter family is a²/2 − 3a − 3b/2 + 65/6, as stated; Lemma C's polynomial n₁ (degree 27) and D (degree 20) have no real root in [0, 1/4], with positive signs, so the inequality holds there; the condition Wq^(−μ) − (q−1) > 0 and the Theorem 2 margin are certified in ball arithmetic for d = 2..13, 20, 30, 40, 60, 100, 200, 400 (smallest margin 0.116 at d = 12, as stated); real-axis max of g(s)/s³ on (0, 1/4] is 14.49 < 15 on a 4000-point grid; **circle bound M₃ ≤ 14.9926 < 15** rigorous from 2,000,000 arcs (upper half; lower half by conjugate symmetry), point maximum 14.8785, consistent with the paper's 14.878500587 ≤ M₃ ≤ 14.878967169. K_d > 3 for d ≤ 7 from the uniform parameters, which is why the paper uses the certificates for d ≤ 7 in Theorem 1: consistent with §1.3.
- **Literature** [literature, 2026-12-08]: Barequet–Shalah 9.3835 / 15.1284 / (2d−2)e + 1/(2d−2); Georgakopoulos–Panagiotis lower bound 2de − 3e + O(1/d) and asymptotic upper bound; Bui 4.5238 (d = 2); Luther–Mertens estimates. GitHub search for polycube growth-constant claims (all repositories): only the three lefttosolve PRs above. The Dec 8 literature-check report (`lab-status/literature/2026-12-08-literature-check.md` on `claude/project-thread-x5w23o`) found no other competing work.

### 3a. d = 5 certificate
[verified, `wincert.py`, own grammar and exact rationals, 2034 s] Certificate `results/window-n1-cert-d5.json.gz` under the N1 rules: 16,244 reachable types, all in the certificate, none missing; x·Φ(U) ≤ U holds for every type (max ratio 0.9999995), no U ≤ 0; 1/x = 19.6531. **VERDICT: PASS.** The lab's own `verify_cert1.py d5` also passes from a fresh copy (8.4 s), and a corrupted copy is rejected (INVALID).

## 4. Not checked
- The PR claims #225956, #225632, #226206 (files not readable here).
- The six-term circle remark K ≤ 2.9371 for d ≥ 10 (not used in any proof) and the floating-point grammar growth rates.
- No human has read the proofs.

## 5. Site-percolation section (added to the paper 2026-12-08, ~06:10 UTC)
Source: overnight lead's note `problems/polycubes/notes/site-percolation.md` (branch 5oobhy @ f376b500), merged into this branch. Two independent referee passes:
- **Overnight referee (branch i24div, `lab-status/referee-2026-12-08/NOTES.md`): HOLDS**, two citation fixes (compare d = 3 with Ashton's unrefereed 0.275908; cite G–P's published version). Its code (own series directly from (3), per-d Arb balls, own 4,000,000-arc circle bound M ≤ 7.945 / 9.828, Corollary B for d ≤ 5000) is in `percolation-referee-i24div/`.
- **Fresh referee of the paper's own section text (this session's helper, code in `percolation-referee-section/`): HOLDS WITH FIXES**, no A or B. Proof checked line by line as written (exploration, (eq:perc1) exponent, δ-pattern and 2A ≤ k, concave maximisation, branching step). Recomputed: Taylor coefficients (i) 1, 0, −71/60, 461/120, (ii) 1, 0, −13/120, 659/120; s² coefficient 65/12 − 5β/2 + β²/2 − 2C and the 55/48 barrier (also for any q = 1 + γs + …, γ = 1 forced); per-d margins 0.0292714 (d = 2), 0.00288247 (d = 28), every d ≤ 20000 in 60 digits; (ii) fails exactly for d ≤ 27 (Φ = 1.00000045 at d = 27); sampled circle maxima 4.09 / 6.07 below M = 5.24 / 7.28; Corollary B in Arb for d ≤ 5000; per-d thresholds 0.2551319, 0.1723165, 0.1292702 (paper states 0.25513, 0.17231, 0.12927, all below), 0.252265 from 9.3835. Five C fixes, all applied: wording of "(ii) fails"; analyticity sentence (ε is not a denominator bounded away from 0; s = 0 removable); dropped "classical relation"; abstract wording "matching the first two terms … explicit error term"; d ≥ 21 consistency, Corollary's d ≤ 11 machine check listed, "cannot give a constant below 55/48 for large d with (6) and q = 1 + O(1/d)".
- Checked by me against the sources: Heydenreich–Matzke, CPC 31 (2022) 430–454, Thm 1.1 (no explicit constant; d > d₀); G–P arXiv:2107.06272 Thm 4.4 (1/(2d) + 2/(2d)² − O(1/(d² log d))) and eq. (16) (0.2522); G–P CPC version Section 1.5 states 0.2522 via inequality (2) (no theorem number; the coordinator's "Theorem 7.1" is G–P's p_c upper bound via interfaces, so it is not cited for this); Ashton, Zenodo 10.5281/zenodo.23489793 (20 Oct 2026): p_c^site(Z³) ≥ 0.275908, Z³ ≤ 0.4427, Z⁴ ≤ 0.3583 (record page read; certificates not run). New PR #226203 (8 Dec): p_c^site(Z³) ≥ 0.26138 from λ₃ ≤ 9.006 (read, not run).
- Lab note error found: the journal/note value p_c^site(Z³) ≥ 0.255132 is slightly too high (f(r(0.255132)) = 9.261996 < 9.2620); the paper states 0.25513, which is correct in interval arithmetic.
- `src/percolation/verify_thmA.py` rerun from this branch: ALL CHECKS PASSED (62 s), log in `results/site-percolation-thmA-rerun-2026-12-08.log`.
