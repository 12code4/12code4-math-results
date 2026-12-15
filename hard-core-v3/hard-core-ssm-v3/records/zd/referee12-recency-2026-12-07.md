# Referee 12 — recency-frame rule on Z^3, SSM for lambda <= 15/16 (2026-12-07)

Fresh referee; wrote none of the material. Cloud container, at most 3 cores, no run above 6 minutes. Nothing committed, nothing posted. Own programs: `src/indep/referee12_recency.cpp` (automaton + brute force), `referee12_wcert.cpp` (exact certificate), `referee12_psi_num.py`, `referee12_psi_bb.py` (per-node factors), `referee12_cmp.cpp` (comparison with the dump under review). Order of work respected: Job A/B numbers were written to this file before `pt_kill3r.c`, `w_check.c`, `results/z3-recency*` or the comparison logs were opened; `pt_kill3.c`, `recency_check.py`, `ssm/xi_bounds.py`, `ssm/sym_check.py` were never opened. (Section 7 of the notes sits in the same file as the proofs, so I saw the earlier helper's summary while reading; my checks below are my own.)

## Verdict: HOLDS — with one code defect and one unfilled results entry to fix (neither affects the K = 18 certificate)

What was verified, and at what level:

| item | level |
|---|---|
| Notes: Lemma 0, Lemma A, Lemma B, Lemma T, Prop 2, Cor C; use of draft Thm 4.1 / Cor 5.3 with a non-invariant refinement | **read as referee, no gap found** (nits below). Draft taken as given. |
| Automaton K = 18, rank string `9 7 1 3 5 4 / 9 5 7 1 3 0 0` | **[verified] by an independent program written from the notes**: 63,450,713 states incl. root, 234,160,709 distinct (state,target) pairs, same degree counts; identical multiset of depth-24 unfolding fingerprints as `d18B.bin` |
| Soundness of my step function | **[verified]** brute force with full history, all walks of T^rho from the origin and all their T^rho children: n <= 11 at K = 4, 6, 8; n <= 12 at K = 10; n <= 13 at K = 12 (not run at K = 14, 16, 18: same code, K is a parameter) |
| Exact certificate, lambda = 15/16, q = 179/100, **K = 18**, the five P_d of the claim | **[verified] exact integer arithmetic (128-bit), my own vector, my own automaton, all 63,450,712 non-root states**, max ratio 0.999386669266 < 1 - 2^-20 |
| Control lambda = 939/1000, K = 18 | **fails, [verified] exactly**: integer y >= 0 with P_deg (M y)_s >= 2^40 y_s at all non-root states, so rho >= 1 for those P (float rho 1.000486964) |
| P_d/2^40 >= alpha_{15/16,179/100}(d), d = 1..5 | **numerical** (direct d-variable maximisation, no two-value reduction): maxima are the diagonal points, margins below. **Rigorous, conditional on the draft's two-value lemma**: own interval branch and bound (mpmath `iv`, 100 bits) for j = 1..4, and the closed form for d = 1 |

So the chain (draft as given) + (notes) + (automaton) + (certificate) + (P_d bounds) is confirmed end to end at K = 18, lambda = 15/16. I did not need the K = 16 / lambda = 0.934 fallback.

**Fixes requested** (details in Job D):
1. `src/pt_kill3r.c` line 114: `R[12]` with `R = RKR + 6` reads `RKR[18]`, past the end of `RKR[13]` (undefined behaviour). The straight-context rank of P is therefore never read. In the binary I built (gcc 13.3.0, -O2) the word read is `RK3[2]`, which is 0 when `KILL3` is unset, and the certified string has sP = 0, so the automaton is the specified one — confirmed by my program agreeing exactly. Fix: `R[6]`. The results-file statement "P irrelevant" (level search) is an artefact of this bug: with sP = 100 my program gives 2,312 states at K = 10 instead of 2,140, while `pt_kill3r` does not change.
2. `results/z3-recency-rule-2026-12-07.md` line 84: the two-value row for 15/16 still reads `SYM18` (placeholder; no sym log in `logs/k18/`). A `sym_check.py 15/16 ...` process of another session was still running while I worked. My own branch and bound below proves the four families, so the claim does not hang on it, but the file must be filled in.

## Job A — own automaton and own certificate

Program: `referee12_recency.cpp`. Unlumped step function on stored step strings (R1, R2 with all contexts enumerated, trimming of Lemma T), all six steps tried one by one from the canonical representative (no stabiliser shortcut), canonical form = axes renamed by first use with first use positive. "Transitions" counts distinct (state,target) pairs including the root's single pair (root -> [e], multiplicity 6).

| K | states incl. root | transitions | sum of mult. | non-root states of out-degree 0 / 1 / 2 / 3 / 4 / 5 |
|---|---|---|---|---|
| 12 | 25,866 | 96,772 | 97,761 | 30 / 451 / 2,190 / 6,125 / 10,796 / 6,273 |
| 14 | 334,017 | 1,243,182 | 1,247,385 | 685 / 7,274 / 30,963 / 80,797 / 135,697 / 78,600 |
| 16 | 4,520,222 | 16,741,091 | 16,759,811 | 12,037 / 111,086 / 440,500 / 1,104,262 / 1,806,747 / 1,045,589 |
| 18 | 63,450,713 | 234,160,709 | 234,246,979 | 196,244 / 1,668,665 / 6,351,489 / 15,589,524 / 25,117,192 / 14,527,598 |

Root degree 6 in all cases; no transition enters the root; max stored length K - 1. (K = 4, 6, 8, 10: 5, 24, 199, 2,140 states.) K = 18 build: 141 s on one core, about 2.7 GB.

Walk counts a_n from the root, n = 1..K:
- K = 12: 6 30 150 702 3222 14358 64014 281502 1239246 5416350 23736246 103747806
- K = 14: 6 30 150 702 3222 14358 64014 281454 1238526 5408382 23632158 102799182 447965214 1948627854
- K = 16: 6 30 150 702 3222 14358 64014 281454 1238478 5407662 23624190 102712806 446756742 1937332902 8411665398 36476227254
- K = 18: 6 30 150 702 3222 14358 64014 281454 1238478 5407614 23623470 102704838 446665998 1936302366 8396340414 36330403398 157345465614 680814449166

Brute force (full history, strict kills at 1 <= i <= j-2): c_n, n = 0..13 = 1 6 30 150 702 3222 14358 64014 281454 1238478 5407614 23623422 102704070 446657262. For every walk of T^rho and each of its T^rho children the unlumped step function accepted the step, the stored string was a state of the lumped automaton, and the lumped transition was present: no failure (K = 4, 6, 8 to n = 11; K = 10 to n = 12; K = 12 to n = 13). a_n >= c_n everywhere, with equality for n <= K/2 + 1 (K = 18: a_11 = 23623470 > c_11 = 23623422), as section 5 of the notes predicts. Equivariance of the step function under random signed permutations: about 1.2 million (state, step) pairs per K, no failure.

Certificate (`referee12_wcert.cpp`, own automaton `a18.bin`, K = 18, lambda = 15/16, q = 179/100, P = 217846607611 244140028823 251692560454 253950311747 254202803822):
- float power iteration (57 iterations): Collatz–Wielandt ratios in [0.999386669261, 0.999386669269] on the support; 211,699 states with exactly zero float entry (they cannot reach the recurrent part), min positive entry 1.8e-4 of the max;
- x_s = max(1, floor(2^60 v_s)); no entry had to be raised;
- **exact check P_{deg s} (M x)_s <= (2^40 - 2^20) x_s: 63,450,712 states checked (all non-root), 196,244 of degree 0, 0 violations; max ratio P_deg (Mx)_s / (2^40 x_s) = 0.999386669266** (theta = 0.999999046326). x ranges over [1, 2^60]; deg = sum of multiplicities; the root has no row and no x.
- Control lambda = 939/1000, P = 218070616337 244401442449 251966523702 254229208569 254483546545: float ratios in [1.000486963768, 1.000486963776]; **exact: 63,239,013 positive entries y, 0 violations of P_deg (M y)_s >= 2^40 y_s, min ratio 1.000486963768. FAILS as expected.**
- For information, K = 16 with the 15/16 weights: rho = 1.001709633 (exact lower check passes), so K = 16 does not reach 15/16.

## Job B — per-node factors, lambda = 15/16, q = 179/100 (a = 179/79, p = 179/158)

Numerical, direct in d variables (`referee12_psi_num.py`: 4000 random starts per d, projected gradient ascent on log Psi_d, 60-digit Newton polish). The only local maxima found are the diagonal points with k <= d equal coordinates (the rest zero); the global one has k = d.

| d | max Psi_d found | at t_i = | 2^40 * max | P_d | P_d/2^40 - max | relative |
|---|---|---|---|---|---|---|
| 1 | 0.198130316822273914 | 0.581929503245 | 217846587161.03 | 217846607611 | 1.86e-8 | 9.4e-8 |
| 2 | 0.222039591636583867 | 0.400623216248 | 244135112831.06 | 244140028823 | 4.47e-6 | 2.01e-5 |
| 3 | 0.228908431007995573 | 0.304758739093 | 251687481589.25 | 251692560454 | 4.62e-6 | 2.02e-5 |
| 4 | 0.230961792473722229 | 0.245765098186 | 253945176396.85 | 253950311747 | 4.67e-6 | 2.02e-5 |
| 5 | 0.231191418072763578 | 0.205859321416 | 254197652413.03 | 254202803822 | 4.69e-6 | 2.03e-5 |

Rigorous (`referee12_psi_bb.py`), **conditional on the draft's two-value lemma**, which I took as given:
- d = 1: xi_q(1) = ((s-1)/(s+1))^(q/2), s = sqrt(31/16) (I re-derived the maximiser t = s/(s+1) by hand); interval value 0.1981303168222739141849890..., P_1/2^40 = 0.19813033542141...: proved, margin >= 1.8599e-8.
- j = 1, 2, 3, 4: sup over [0,1]^2 of Psi^(j) <= P_{j+1}/2^40 proved by dyadic quadtree bisection with the monotone corner bound, exact rational argument of G, 100-bit interval logs/exps: 1,544,313 / 2,326,129 / 3,435,449 / 4,548,713 boxes, deepest level 17 / 18 / 18 / 18, 117–313 s each. With P_2 <= ... <= P_5 this gives alpha(d) <= P_d/2^40 for d = 2..5.
- Level reached: rigorous modulo (i) the two-value lemma of the draft, (ii) correctness of mpmath's interval `exp`/`log` and Python `Fraction`. Without the two-value lemma: numerical only.
- The control weights at 939/1000 are likewise above my numerical maxima (same relative margins), so the control uses legitimate weights.

## Job C — the proofs in notes/kill-rule-zd.md

No gap or error found in anything the claim uses. What I checked, statement by statement:

- **Lemma 0.** Correct. Direction of the inequality agrees with draft Def 2.2(c) and Lemma 2.1 (earlier neighbours are fixed to 0; higher rank = earlier): a strict kill rho(v_{i+1}) < rho(v_j) gives pi(v_j) < pi(v_{i+1}).
- **Lemma A.** Correct. I checked: the string tau(s) itself (not only its orbit) is reachable, by induction with tau(tau(s').e) = tau(s'.e) and soundness applied to the pair w', w'.e, both in T^+_pi(v) ⊆ T(v); M is well defined by invariance of Rej and equivariance of tau; child w.e -> step g^{-1}e is injective and lands in the right target; the root has six children in T^+ (no kills at index 0) and the automaton accepts all six; no transition enters the root because tau(s) is never empty. This is exactly Def 5.1 of the draft.
- **Lemma B.** Correct. The index i = n - L + j satisfies 1 <= i <= (n+1) - 2 because 1 <= j <= L - 1, and the true history up to v_i is one of the quantified histories. The back direction never needs a rank (u = u_{j-1} is caught by R1).
- **Lemma T.** Correct: q_k(n+1) >= q_k(n), so indices dropped stay dropped and k*(n+1) is a minimum over stored indices; q_n(n+1) = 2 <= K; the l1 norm is B_d-invariant.
- **Prop 2.** (a) correct. (b), (c) correct as stated, but see nit 3: the certified string has straight O = P = 0, which is harmless because O and P never occur together.
- **Section 5, "Automaton", and Cor C.** The list of contexts is complete: for j >= 2 the flag is fixed by t_{j-1}, t_j and the recency list is (list of the stored steps) + (any extension by distinct unseen signed axes, possibly empty); for j = 1 the cases "no previous step", "previous step = a", "previous step perpendicular" give (straight, any extension) and (turn, nonempty extension). Soundness needs only completeness, which holds. I also checked the side remark that every listed context is realised by a self-avoiding history (legs on the unseen axes cannot meet the stored vertices).
- **Applying Thm 4.1 / Cor 5.3 to a non-symmetric tie-breaking refinement.** Legitimate. Thm 2.3 allows any order at any walk; Lemma 2.5 uses only that orders are restricted to induced subgraphs; Thm 4.1 needs W_l((v)) <= C theta^l for every v, with constants independent of v; Def 5.1 / Lemma 5.2 / Cor 5.3 are abstract and ask for a map Sigma on the nodes of T^+(v) for every v, which Lemma A supplies from T^+_pi(v) ⊆ T^rho(v) (Lemma 0) with one automaton for all v. Symmetry is used only for Rej and tau, never for pi. Monotonicity of alpha in d covers c(w) <= deg Sigma(w). Degrees 0..5 occur at non-root states; P_1..P_5 cover them (alpha(0) = 0).
- **Prop 1** (motivation only): correct.

Nits (none affects the claim):
1. Section 1 defines a rank rule on self-avoiding step strings and on E minus the back step; section 2.1 on every walk and all of N(v_i). Say once that values at the back neighbour and on non-self-avoiding walks are arbitrary.
2. Prop 1(b) proof: "compose with the reflection in an axis different from that of a and y when d >= 4" — such an axis exists already for d = 3 (the third axis), so the separate d = 3 argument is not needed; as written it reads as if the composition failed for d = 3.
3. Prop 2(b), (c) assume pairwise distinct ranks "in each context"; the rule actually certified has O = P = 0 in the straight context. State the hypothesis as "distinct among classes that can occur together" (O needs r >= 2, P needs r = 1).
4. Lemma A: prefix-closedness of T(v) is not used (the notes' section 7 already says so); the statement could drop it.
5. Section 5: "the stored steps before u_j be t_1 ... t_j" — say explicitly that the exit u_j -> u_{j+1} is t_{j+1} and is not part of the context.
6. Section 0 item 6 and section 6 point to the results file, whose first half still describes rule A / K = 16 / 0.933; the notes nowhere name the rank string of the 15/16 claim.

## Job D — code against the specification

`src/pt_kill3r.c`:
- `rnkR`: turn flag, S, and the scan over earlier axes (F2/B2 at the second axis, F3/B3 at the third) match the definition. **Defect: line 114 `R[12]`** (see Fixes 1): out-of-bounds read; intended `R[6]` (= `RKR[12]`, sP). Harmless for the string of the claim only because the word read happened to be 0 = sP; confirmed by exact agreement with my automaton. The back direction falls through to the U rank; it is never queried (R1 comes first in `child`, and `brec` breaks on the equal vertex at j - 1 before reaching j).
- `certain`: unseen axes = axes absent from st[0..m-1]; all injective signed sequences of length 0..nu; for m = 1 additionally the variant with one extra step a in front. With `rnkR` on the concatenated history this is exactly the context set of section 5 (m = 1: [a] alone and ext + a + a are straight, ext + a with nonempty ext is turn; m >= 2: flag from the stored steps). Same set as in my program.
- `child`: R1 over stored vertices u_0..u_{L-1}; R2 over j = 1..L-1 with unit difference, a = s[j-1], exit b = s[j], `certain(s, j, b, cd)`; trimming drops the oldest vertex while (stored steps) + dist > K, which is the minimum of Lemma T (BRIDGE and POLICY are 0 unless set in the environment). Matches R1/R2/Lemma T.
- BFS: steps on used axes one by one; one representative of the unused axes with multiplicity 2(D - used). Justified by Remark (3) of section 2.2; my program does not use this shortcut and gets the same automaton.
- `brec`: strict kills with the full history at 1 <= j <= n - 1 and the soundness assertion on the raw stored suffix. Matches T^rho. At K = 18 with VALN = 11 the test reaches trimmed states only at n = 10, 11; my tests at K = 4..12 exercise trimming much more.
- In DUMP mode a_n is not printed and elsewhere only to n = 16, so there is no a_17, a_18 of that program to compare with.

`src/w_check.c`, WCERT mode:
- deg = sum of multiplicities per row (line 90), for all states including the root.
- Exact check (lines 128–135) runs over **all** states, root included, in u128: P[deg] * S * 2^20 <= (2^20 - 1) * 2^40 * x_i, x_i >= 1. No overflow for P < 2^40, x <= 2^58, deg <= 12 (P is not range-checked; nit).
- Root row: it **is** checked, with P_6. So six weights must be supplied (the log directory has `pvals-15_16.txt` with P_6 := P_5). That is stronger than Cor 5.3 needs and harmless: x_root is free and no transition enters state 0 (I checked this in `d18B.bin`). P_6 = P_5 is not shown to bound alpha(6) and does not need to be.
- Degree above the number of weights: the program prints "need ... weights ... FAIL" and exits with status 7 before any check. Degree 0: P[0] = 0, passes.
- Targets are not validated against nst (nit; I validated the dump: 0 malformed rows or targets, 0 zero multiplicities, 0 duplicate pairs).
- The printed max ratio is a double; the pass/fail decision is exact.

Comparison of my numbers with the results file and logs:
- K = 12, 14, 16, 18 states: 25,866 / 334,017 / 4,520,222 / 63,450,713 — equal. Transitions K = 16: 16,741,091, K = 18: 234,160,709 — equal. Degree counts K = 18: equal in all six classes.
- a_n at K = 16 (build-k16B.log): all 16 values equal. c_n to n = 11: equal.
- d18B.bin against my a18.bin (`referee12_cmp.cpp`): same sizes; root fingerprints equal; sorted arrays of depth-24 unfolding fingerprints identical in all 63,450,713 positions (43,723,306 distinct values).
- Float rho: 0.999386669262 (theirs) vs [0.999386669261, 0.999386669269] (mine); control 1.000486963770 vs [1.000486963768, 1.000486963776]. Max ratio of the two certificates: 0.999386669577 (their vector, double) and 0.999386669266 (mine, exact integers): different vectors, both pass.
- wscan-k18B.log: lambda* = 0.938364 at q = 1.79 is consistent with pass at 0.9375 and fail at 0.939 (float; not rechecked).

## Not checked
- The draft itself (Thm 2.3, Lemma 2.5, section 3 including the two-value lemma, Thm 4.1, Def 5.1, Lemma 5.2, Cor 5.3): taken as given, as instructed. My rigorous P_d bounds depend on the two-value lemma; without it Job B is numerical.
- Lemma 5.4' and the line-by-line check of `pt_kill3.c` in section 3 of the notes (Entry 24 rule; not used for this claim); section 4; the Z^4 side check; the rank searches (`search_killr*.py`).
- `src/ssm/xi_bounds.py`, `src/ssm/sym_check.py`, `src/indep/recency_check.py`, `recency_xcheck.py`: not opened.
- Brute force beyond n = 13, and brute force at K = 14, 16, 18.
- The comparison with d18B.bin is by 64-bit fingerprints of depth-24 unfoldings, not an explicit isomorphism.
- Correctness of gcc, glibc, mpmath interval arithmetic, hardware. Each program was run once.
- Optimality of q, K or the rank string; whether lambda slightly above 15/16 could be certified.
- Not done because I may write only under notes/ and src/indep/: no JOURNAL.md entry, no STATUS.md update, no fix of `pt_kill3r.c` or of the results file.

## Appendix: raw output of my programs (recorded before the code under review was opened)
```
== k10.log
K=10 ranks turn S,F2,B2,F3,B3,O = 9 7 1 3 5 4 ; straight S,F2,B2,F3,B3,O,P = 9 5 7 1 3 0 0
states incl. root = 2140
transitions (distinct (state,target) pairs, incl. the root's 1) = 8009 ; sum of multiplicities = 8261
non-root states by out-degree 0..5: 0 22 153 482 929 553 ; root degree 6
max stored length = 9 ; build time 0.0 s
a_n (n=1..10): 6 30 150 702 3222 14358 64062 282222 1248774 5502726
equivariance self-test: 12834 (state,step) pairs OK
brute force (full history, strict kills) OK up to n=12: every walk of T^rho and each of its T^rho-children accepted by the unlumped step function and present in the lumped automaton
c_n (n=0..12): 1 6 30 150 702 3222 14358 64014 281454 1238478 5407614 23623422 102704070
extra accepted steps from T^rho nodes that are not T^rho children, by child length: 0 0 0 0 0 48 576 7416 58392 321288 2032128
total time 32.4 s
== k12.log
K=12 ranks turn S,F2,B2,F3,B3,O = 9 7 1 3 5 4 ; straight S,F2,B2,F3,B3,O,P = 9 5 7 1 3 0 0
states incl. root = 25866
transitions (distinct (state,target) pairs, incl. the root's 1) = 96772 ; sum of multiplicities = 97761
non-root states by out-degree 0..5: 30 451 2190 6125 10796 6273 ; root degree 6
max stored length = 11 ; build time 0.0 s
a_n (n=1..12): 6 30 150 702 3222 14358 64014 281502 1239246 5416350 23736246 103747806
equivariance self-test: 155190 (state,step) pairs OK
brute force (full history, strict kills) OK up to n=13: every walk of T^rho and each of its T^rho-children accepted by the unlumped step function and present in the lumped automaton
c_n (n=0..13): 1 6 30 150 702 3222 14358 64014 281454 1238478 5407614 23623422 102704070 446657262
extra accepted steps from T^rho nodes that are not T^rho children, by child length: 0 0 0 0 0 0 48 576 5856 81240 655632 3624240
total time 164.1 s
== k14.log
K=14 ranks turn S,F2,B2,F3,B3,O = 9 7 1 3 5 4 ; straight S,F2,B2,F3,B3,O,P = 9 5 7 1 3 0 0
states incl. root = 334017
transitions (distinct (state,target) pairs, incl. the root's 1) = 1243182 ; sum of multiplicities = 1247385
non-root states by out-degree 0..5: 685 7274 30963 80797 135697 78600 ; root degree 6
max stored length = 13 ; build time 0.4 s
a_n (n=1..14): 6 30 150 702 3222 14358 64014 281454 1238526 5408382 23632158 102799182 447965214 1948627854
equivariance self-test: 1002048 (state,step) pairs OK
total time 0.7 s
== k16.log
K=16 ranks turn S,F2,B2,F3,B3,O = 9 7 1 3 5 4 ; straight S,F2,B2,F3,B3,O,P = 9 5 7 1 3 0 0
states incl. root = 4520222
transitions (distinct (state,target) pairs, incl. the root's 1) = 16741091 ; sum of multiplicities = 16759811
non-root states by out-degree 0..5: 12037 111086 440500 1104262 1806747 1045589 ; root degree 6
max stored length = 15 ; build time 7.6 s
a_n (n=1..16): 6 30 150 702 3222 14358 64014 281454 1238478 5407662 23624190 102712806 446756742 1937332902 8411665398 36476227254
equivariance self-test: 1179192 (state,step) pairs OK
dumped to a16.bin
total time 8.4 s
== k18.log
K=18 ranks turn S,F2,B2,F3,B3,O = 9 7 1 3 5 4 ; straight S,F2,B2,F3,B3,O,P = 9 5 7 1 3 0 0
states incl. root = 63450713
transitions (distinct (state,target) pairs, incl. the root's 1) = 234160709 ; sum of multiplicities = 234246979
non-root states by out-degree 0..5: 196244 1668665 6351489 15589524 25117192 14527598 ; root degree 6
max stored length = 17 ; build time 141.4 s
a_n (n=1..18): 6 30 150 702 3222 14358 64014 281454 1238478 5407614 23623470 102704838 446665998 1936302366 8396340414 36330403398 157345465614 680814449166
equivariance self-test: 1197186 (state,step) pairs OK
dumped to a18.bin
total time 150.2 s
== wc18_15_16.log
n=63450713 (incl. root) K=18  P1..P5 = 217846607611 244140028823 251692560454 253950311747 254202803822
non-root degree counts 0..5: 196244 1668665 6351489 15589524 25117192 14527598 ; root degree 6
iter 25: ratio over states with x>1e-280: min 0.999370513917 max 0.999413037305
iter 50: ratio over states with x>1e-280: min 0.999386669085 max 0.999386669301
iter 57: ratio over states with x>1e-280: min 0.999386669261 max 0.999386669269
float vector: max 1, min positive 1.820e-04, exact zeros 211699 ; float rho in [0.999386669261, 0.999386669269] restricted to positive support (lower bound valid, upper bound only if no zeros matter)
fix-up sweep 1: raised 0 entries
EXACT CHECK: states checked 63450712 (all non-root: yes), degree-0 states among them 196244, x<=0 entries 0, violations 0
x range: min 1 max 1152921504606846976 ; max ratio P_deg (Mx)_s / (2^40 x_s) = 0.999386669266 ; theta = 1-2^-20 = 0.999999046326
RESULT: CERTIFICATE VERIFIED (exact integer arithmetic)
== wc18_939.log
n=63450713 (incl. root) K=18  P1..P5 = 218070616337 244401442449 251966523702 254229208569 254483546545
non-root degree counts 0..5: 196244 1668665 6351489 15589524 25117192 14527598 ; root degree 6
iter 25: ratio over states with x>1e-280: min 1.000470790585 max 1.000513361401
iter 50: ratio over states with x>1e-280: min 1.000486963592 max 1.000486963808
iter 57: ratio over states with x>1e-280: min 1.000486963768 max 1.000486963776
float vector: max 1, min positive 1.819e-04, exact zeros 211699 ; float rho in [1.000486963768, 1.000486963776] restricted to positive support (lower bound valid, upper bound only if no zeros matter)
lowering sweep 1: lowered 0 entries
EXACT LOWER CHECK: y >= 0 with 63239013 positive entries, violations of P_deg (My)_s >= 2^40 y_s: 0, min ratio on support 1.000486963768
RESULT: FAILS -- exact proof that rho(diag(P/2^40) M') >= 1, no certificate exists for these P on this automaton
== psi_15_16.log
lambda=15/16 q=179/100  a=2.265822784810 p=1.132911392405  starts per d: 4000
d=1: local maxima reached (double value, #starts, support size, point):
    0.198130316822274  x 4000  k=1  mp value 0.198130316822273914184989  t=['0.581929503245']
  d=1: max found = 0.198130316822273914184989 ; 2^40*max = 217846587161.03298708 ; P_d = 217846607611 ; margin P_d/2^40 - max = 1.8599137e-8 (relative 9.38732e-8) ; OK
d=2: local maxima reached (double value, #starts, support size, point):
    0.222039591636584  x 3165  k=2  mp value 0.2220395916365838670923711  t=['0.400623216248', '0.400623216248']
    0.198130316822274  x  835  k=1  mp value 0.198130316822273914184989  t=['0.581929503245']
  d=2: max found = 0.2220395916365838670923711 ; 2^40*max = 244135112831.05864354 ; P_d = 244140028823 ; margin P_d/2^40 - max = 4.4710686e-6 (relative 2.01364e-5) ; OK
d=3: local maxima reached (double value, #starts, support size, point):
    0.228908431007996  x 2338  k=3  mp value 0.2289084310079955730646916  t=['0.304758739093', '0.304758739093', '0.304758739093']
    0.222039591636584  x 1265  k=2  mp value 0.2220395916365838670923711  t=['0.400623216248', '0.400623216248']
    0.198130316822274  x  397  k=1  mp value 0.198130316822273914184989  t=['0.581929503245']
  d=3: max found = 0.2289084310079955730646916 ; 2^40*max = 251687481589.25140501 ; P_d = 251692560454 ; margin P_d/2^40 - max = 4.6192006e-6 (relative 2.01793e-5) ; OK
d=4: local maxima reached (double value, #starts, support size, point):
    0.230961792473722  x 1463  k=4  mp value 0.2309617924737222293976911  t=['0.245765098186', '0.245765098186', '0.245765098186', '0.245765098186']
    0.228908431007996  x 1676  k=3  mp value 0.2289084310079955730646916  t=['0.304758739093', '0.304758739093', '0.304758739093']
    0.222039591636584  x  678  k=2  mp value 0.2220395916365838670923711  t=['0.400623216248', '0.400623216248']
    0.198130316822274  x  183  k=1  mp value 0.198130316822273914184989  t=['0.581929503245']
  d=4: max found = 0.2309617924737222293976911 ; 2^40*max = 253945176396.84503415 ; P_d = 253950311747 ; margin P_d/2^40 - max = 4.6705738e-6 (relative 2.02223e-5) ; OK
d=5: local maxima reached (double value, #starts, support size, point):
    0.231191418072764  x  701  k=5  mp value 0.2311914180727635783822619  t=['0.205859321416', '0.205859321416', '0.205859321416', '0.205859321416', '0.205859321416']
    0.230961792473722  x 1707  k=4  mp value 0.2309617924737222293976911  t=['0.245765098186', '0.245765098186', '0.245765098186', '0.245765098186']
    0.228908431007996  x 1128  k=3  mp value 0.2289084310079955730646916  t=['0.304758739093', '0.304758739093', '0.304758739093']
    0.222039591636584  x  379  k=2  mp value 0.2220395916365838670923711  t=['0.400623216248', '0.400623216248']
    0.198130316822274  x   85  k=1  mp value 0.198130316822273914184989  t=['0.581929503245']
  d=5: max found = 0.2311914180727635783822619 ; 2^40*max = 254197652413.02602688 ; P_d = 254202803822 ; margin P_d/2^40 - max = 4.6851792e-6 (relative 2.02654e-5) ; OK
diagonal values xi_q(k) = k^(q-1) sup_t (t G(lam (1-t)^k))^(q/2), 1-D maximisation (cross-check only):
    k=1: xi = 0.198130316822273914184989 at t = 0.581929503245327
    k=2: xi = 0.2220395916365838670923711 at t = 0.400623216248107
    k=3: xi = 0.2289084310079955730646916 at t = 0.30475873909251
    k=4: xi = 0.2309617924737222293976911 at t = 0.245765098186331
    k=5: xi = 0.2311914180727635783822619 at t = 0.205859321415844
== bb_j1.log
d=1: xi_q(1) in [0.198130316822273914184989, 0.198130316822273914184989], P_1/2^40 = 0.1981303354214105638675392: PROVED alpha(1) <= P_1/2^40 (margin >= 1.85991e-8)
j=1: PROVED sup Psi^(1) <= P_2/2^40 = 244140028823/2^40 ; boxes examined 1544313, deepest level 17, smallest log-slack of an accepted box 5.2254e-10, 117 s
done
== bb_j2.log
d=1: xi_q(1) in [0.198130316822273914184989, 0.198130316822273914184989], P_1/2^40 = 0.1981303354214105638675392: PROVED alpha(1) <= P_1/2^40 (margin >= 1.85991e-8)
j=2: PROVED sup Psi^(2) <= P_3/2^40 = 251692560454/2^40 ; boxes examined 2326129, deepest level 18, smallest log-slack of an accepted box 1.3277e-11, 149 s
done
== bb_j3.log
d=1: xi_q(1) in [0.198130316822273914184989, 0.198130316822273914184989], P_1/2^40 = 0.1981303354214105638675392: PROVED alpha(1) <= P_1/2^40 (margin >= 1.85991e-8)
j=3: PROVED sup Psi^(3) <= P_4/2^40 = 253950311747/2^40 ; boxes examined 3435449, deepest level 18, smallest log-slack of an accepted box 3.2142e-13, 236 s
done
== bb_j4.log
d=1: xi_q(1) in [0.198130316822273914184989, 0.198130316822273914184989], P_1/2^40 = 0.1981303354214105638675392: PROVED alpha(1) <= P_1/2^40 (margin >= 1.85991e-8)
j=4: PROVED sup Psi^(4) <= P_5/2^40 = 254202803822/2^40 ; boxes examined 4548713, deepest level 18, smallest log-slack of an accepted box 6.1744e-11, 313 s
done
== psi_939.log
  d=1: max found = 0.1983340515559653574384392 ; 2^40*max = 218070595869.70857572 ; P_d = 218070616337 ; margin P_d/2^40 - max = 1.8614893e-8 (relative 9.38563e-8) ; OK
  d=2: max found = 0.2222773411617495489945866 ; 2^40*max = 244396521198.47653352 ; P_d = 244401442449 ; margin P_d/2^40 - max = 4.4758513e-6 (relative 2.01363e-5) ; OK
  d=3: max found = 0.2291575941110123508845265 ; 2^40*max = 251961439318.23110157 ; P_d = 251966523702 ; margin P_d/2^40 - max = 4.6242201e-6 (relative 2.01792e-5) ; OK
  d=4: max found = 0.2312154425375447711377967 ; 2^40*max = 254224067591.40404331 ; P_d = 254229208569 ; margin P_d/2^40 - max = 4.6756919e-6 (relative 2.02222e-5) ; OK
  d=5: max found = 0.2314467469319256594728557 ; 2^40*max = 254478389462.58151571 ; P_d = 254483546545 ; margin P_d/2^40 - max = 4.6903391e-6 (relative 2.02653e-5) ; OK
```

```
== cmp18.log (after Job D reading)
mine: 63450713 states 234160709 transitions ; theirs: 63450713 states 234160709 transitions
theirs: malformed rows/targets 0, transitions into state 0 (root) 0, zero multiplicities 0, duplicate (state,target) pairs 0
root fingerprints after 24 rounds: mine 4f30bdb505ad9923 theirs 4f30bdb505ad9923 (equal)
sorted fingerprint arrays: 0 positions differ ; 43723306 distinct fingerprints among 63450713 states
RESULT: automata have identical multisets of depth-24 unfolding fingerprints
```
