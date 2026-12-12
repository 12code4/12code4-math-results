# Final check of κ₃ ≤ 1.4374412710 before publishing (2026-12-04)

Checker: Claude (independent subagent). Part A was written from the theorem statement only; `src/diagtube.c`,
`src/indep/` and `src/exact/` were read only after Part A had finished. Nothing was posted or committed.
Machine: cloud container, 4 cores, 15 GB. Code: `src/exact-mod/` (`ringcert.c`, `validate.py`, `finish.py`,
`verify_entries.py`), uncommitted on top of e5bcb1a2.

## Part A — exact certificate for (a,B) = (5,8)  **[verified, exact integer arithmetic]**

**Method.** V_s = v_s·2^K with K = 36 (smallest K making every float32 entry an integer; each conversion checked
exact; all v_s > 0, normal; max V < 2^42.1). W = MMᵀV is computed in `unsigned __int128` using only additions of
nonnegative integers. Overflow is impossible: every intermediate is a partial sum of the terms of an entry of MᵀV
(≤ 47^5·maxV) or MMᵀV (≤ 47^10·maxV < 2^97.7 < 2^127, checked at start). Algorithm: ring elimination around the
2a lines, conditioning on the wrap output line (47 values), then contracting input lines one at a time with the
kernel K_p(y) = {x : x∩y = ∅, x∩p = ∅}; M is the same map after the line reversal j → −j mod a.
Max of W_s/V_s: every s with double ratio ≥ (1−10⁻¹²)·running max is written out (double ratio has relative error
< 2⁻⁵¹, so the true argmax is always kept), then the max is taken exactly with Python `Fraction`s.

**Validation.** (1) W equals (MMᵀ)V for M built literally from sites (u,z) (dense numpy, random 40-bit V) for
(a,B) = (2,4),(3,4),(2,6),(4,4),(3,6),(2,8). (2) Independent-set counts of Z³/⟨(a,a,0),(0,0,B),(L,−L,0)⟩ built from
(x,y,z) only (quotient by rational coordinates in the lattice basis; branching count) equal tr((MMᵀ)^L) in 7 cases,
e.g. (2,4,3): 62,590,067; (2,6,2): 71,021,147. (3) v66.bin reproduces R = 1412601577155889005377/6267064320 exactly
(25 s, 3 threads, 1.26 GB). (4) For the (5,8) argmax entries, W_s recomputed by a structurally different formula
(MMᵀ)(s,s') = Π_i q(s_i|s_{i+1}|s'_i|s'_{i+1}), summed over all 229,345,007 s' in numpy integers: equal (5 entries).

**Result (v58.bin, SHA-256 f35fb87f…01af):**
- R = max_s (MMᵀv)_s/v_s = **104972211812705410165003 / 25933801472 = 4047698596213.939975556353…**
  (11-way tie; argmax set {207335494, 207339818, 207339912, 212011853, 212011945, 212011947, 212215173, 212215175,
  212219499, 212219591, 212219593}, containing src/indep's argmax 212215173).
- R^{1/80} = 1.437441245051019…
- **1.4374412710^80 ≥ R: true** (margin 1.44·10⁻⁶ relative on the 80th power). κ₃ ≤ 1.4374412710 is certified.
  Sharpest from this vector: κ₃ ≤ 1.4374412451 (10 digits), 1.437441245052 (12 digits, = src/indep's value).
- Consistent with both directed-rounding bounds: diagtube 4047704436644.9263 ≥ R, src/indep 4047698596213.9541 ≥ R.
- Runtime 290 s (M^T pass 141 s, M pass 148 s), 4 threads, peak RSS 8.2 GB.

## Part B — referee read of paper/kappa3-upper.tex (md5 940b14c8…) — summary

Proof of Theorem 2 (Lemma 1, Steps 1–3): checked line by line, correct; no gaps. Code vs §3: matches (details in
the session report). Every table value recomputed (integer power iteration with ringcert): (3,4) 1.4427693,
(4,6) 1.4385724, (5,6) 1.4380011, (3,10) 1.4391777, (4,8) 1.4379598 — all agree; B = 3 values 1.43284, 1.42751,
1.42672 agree. State counts, Lucas numbers, 47^6, 123^5, the C₆×C₈ count (317,960,739 ≈ 3.2·10⁸), roots of the two
certified λ bounds, hashes, runtimes and the 26-case count agree with the logs. Findings (all minor) are listed in
the report to the lead: outdated "exact program has not been run at (5,8)" (l. 227–228), enclosure lower end rounded
up (l. 232), "κ₃ = λ^{1/2N}" (l. 184), iterate numbering 44th vs 20th (l. 210/214), code availability in a private
repository and no LICENSE file (l. 14–15, 237–240), literature details not confirmed by the lit checks (l. 49–51, 248).
