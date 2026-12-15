# Z³ with the recency-frame kill rule: growth table and an SSM certificate at λ = 0.933 (K = 16), 2026-12-07

**Result.** With the recency-frame rule (notes/kill-rule-zd.md §5) the weighted criterion ([HC] Thm 4.1 via Cor 5.3) is certified on Z³ at λ = 933/1000, q = 179/100, memory K = 16. Entry 24 (two-step rule, same K): 0.918. SSŠY: 0.822.

**Status.** Covering lemma: [proved] (notes/kill-rule-zd.md, Lemmas 0, A, B, T, Cor. C). Automaton and certificate: one program family (`src/pt_kill3r.c` = the lead's `pt_kill3.c` + this rule; the lead's `w_check.c`, `ssm/xi_bounds.py`, `ssm/sym_check.py` unchanged). Independent second program for the automaton: see the last section. **Not refereed. The analytic side (ξ bounds, two-value reduction) is the lead's pipeline and was only run, not re-derived, in this session.**

## Rule (d = 3)
At v_i (i ≥ 1), history s_1 … s_i, a = s_i. Axes in order of most recent use: d_1 = a, d_2, d_3. Classes: S = d_1, F_k = d_k, B_k = −d_k, O = unused axes when two axes are used, P = unused axes when one is used. Context: turn (s_{i−1} ∦ a) or straight (s_{i−1} = a or i = 1). Ranks (higher = earlier in the order; a walk dies at v_j if for some 1 ≤ i ≤ j−2 with v_i ∼ v_j the exit v_{i+1} has strictly smaller rank than v_j):

| context | S | F_2 | B_2 | F_3 | B_3 | O | P |
|---|---|---|---|---|---|---|---|
| turn | 9 | 1 | 3 | 5 | 7 | 4 | n/a |
| straight | 9 | 5 | 7 | 1 | 3 | 0 | 0 |

`KILLR="9 1 3 5 7 4 9 5 7 1 3 0 0"`. In words: after a turn, S > B_3 > F_3 > (O) > B_2 > F_2; on a straight run, S > B_2 > F_2 > B_3 > F_3 > (O, P).

Choice of ranks [heuristic]: coordinate search (`src/search_killr.py`) over the 120 orders of (S, F_2, B_2, F_3, B_3) × 11 levels for O, P in each context, by float growth at K = 10; the K = 10 optimum is also a coordinate-wise optimum at K = 12 (logs `search10.log`, `search12.log`). Not a global search: 13 integers, only one context varied at a time.

Automaton: stored suffix as in `pt_kill3.c` (Lemma T), lumped by B_3; a kill at a stored vertex is applied only if it holds for every history compatible with the stored steps (function `certain`).

## Runs (cloud container, 4 cores, 15 GB, gcc 13.3.0; branch claude/amazing-noether-jpxur2, parent commit 22043d76)

Unweighted growth, exact Collatz–Wielandt certificate printed by the program [checked: exact integer certificate]; states include the root.

| K | Entry 24 rule: states / growth | recency rule: states / growth |
|---|---|---|
| 10 | 1,991 / 4.4392271617 | 1,906 / 4.4068921504 |
| 12 | 24,233 / 4.4144424012 | 22,327 / 4.3736434574 |
| 14 | 321,801 / 4.3992688027 | 284,883 / 4.3546181183 |
| 16 | 4,520,956 / 4.3889492216 (Entry 24) | 3,854,007 / **4.3423819342** = 39338445090/9059185877 |

Plain SSŠY route (connective-constant criterion) with 4.34238: λ_c = μ^μ/(μ−1)^{μ+1} = 0.93229 (0.91790 for 4.38895).

| step | program | result |
|---|---|---|
| automaton K = 16 | `pt_kill3r` (`KILLR` as above, `zd 3 16`) | 3,854,007 states, 14,298,669 transitions, 23 s wall; degrees 0: 11212, 1: 101284, 2: 380986, 3: 914670, 4: 1519561, 5: 926293, 6: 1 (root) |
| soundness test [checked] | same, `VALN=11`: brute force with the full history; every free walk of length ≤ 11 from the origin is fed through the unlumped step function | no rejection of a free walk; c_n = 6 30 150 702 3222 14310 63678 279822 1230654 5375454 23490222; a_n ≥ c_n with a_n = c_n for n ≤ 9 at K = 16 (a_10 = 5375502). Equality is not expected (notes §5) |
| regression [checked] | `KILLR="3 0 1 2 2 2 1 0 0 0 0 0 0"` | reproduces Entry 24 at K = 10, 12, 14: same states, transitions, a_n and growth as `pt_kill3` |
| float q-scan [heuristic] | `w_check` `WSCAN="1.72 1.88 9 0.90 0.96"` | λ*(q) = 0.92536, 0.93066, 0.93234, **0.93398**, 0.93382, 0.93344, 0.93307, 0.93270, 0.93232 at q = 1.72 … 1.88 (Entry 24 rule: max 0.91939) |
| rigorous ξ bounds | `ssm/xi_bounds.py 933/1000 179/100 6` | P_1 = 217173291228; P_d (d ≥ 2) = ⌈1.00002·P⌉: 243354430325, 250869311643, 253112273140, 253359241036, 253359241036 (P_6 = P_5, root row only) |
| two-value families j = 1..4 | `ssm/sym_check.py 933/1000 179/100 P_2/2^40 … P_5/2^40` | **ALL PASS** (j = 1..4; 1.5M–4.6M boxes each; about 20 min on one core; log `sym-933.log`) |
| exact certificate [checked: u128 check on all states] | `w_check` `WCERT` | **PASS**, max ratio 0.999278287 against θ = 1 − 2⁻²⁰ (2 s) |
| control λ = 187/200 = 0.935 | same with its own ξ bounds | **FAIL** as expected, max ratio 1.000753 |

Logs: `results/z3-recency-2026-12-07-logs/`. The dump (≈ 130 MB) is not stored; it is rebuilt in 10 s.

## Independent second program
`src/indep/recency_check.py` (helper agent; pure Python; written from notes/kill-rule-zd.md §§2.3, 3, 5 without opening `pt_kill3r.c` or `pt_kill3.c`). Logs: `results/z3-recency-2026-12-07-logs/indep/`.

**[checked: two programs agree]** for both rules at K = 10, 12, 14, 16: number of states, number of distinct (state, target) transitions, the count of states by out-degree, the walk counts a_n for all n ≤ K, and the growth to 9 decimals (float power iteration on its side). For K = 16 with the recency rule: 3,854,007 states, 14,298,669 transitions, degrees 0: 11212 … 5: 926293, a_16 = 36442079526, 4.3423819340. For the Entry 24 rule at K = 16 it also reproduces the lead's automaton (4,520,956 states, 17,044,252 transitions, same degree counts, a_16 = 40655823246, 4.3889492215), so the lead's automaton now has a second program as well.

Its own tests: free-walk counts c_n (n ≤ 10, full history, no symmetry reduction) equal the C program's; every free walk of length ≤ 10 and each of its free children is accepted by its unlumped step function at K = 10, 12, 14 (20,904,084 triples for the recency rule, 21,802,716 for Entry 24's); 300 random free walks of length 120 per rule with all children checked; its canonical form is a complete B_3-orbit invariant (48 images) and its step function is B_3-equivariant; the context enumeration for R2 equals the set of contexts of all self-avoiding histories with up to 5 extra leading steps, for all 912 stored prefixes of length ≤ 4 (`src/indep/recency_xcheck.py`).

**Not covered by the second program:** the weighted certificate itself (`w_check.c` on the dump) and the ξ / two-value bounds. Since the two automata agree in states, transitions and degrees, an independent certificate needs only a second weighted check on either automaton.

## Z⁴ (side check, K ≤ 10, ranks not tuned for d = 4) [checked: exact CW certificates; soundness test n ≤ 7]
K = 8: 6.5688467 (Entry 24 rule) against 6.5590757 (recency, F_3/B_3 ranks shared by the third and fourth axis). K = 10: 6.5188014 against 6.4857264. The rule and the lemmas are stated for every d ≥ 3.

---

# Update (2026-12-07, after J's answer to Q5): systematic rank search, rule B, K = 18, λ = 15/16

## Systematic rank search (float growth; chooses the rule only) [heuristic for the choice; every rank string is a valid rule]
Ties never help (a refinement kills a superset of walks, in the tree and in the automaton), so total orders of the five singleton classes (S, F_2, B_2, F_3, B_3) suffice; only the levels of the tie classes O and P are extra.
- Exhaustive, all 120 × 120 = 14,400 pairs (turn order, straight order), O/P levels fixed: K = 10 (29 s) and K = 12 (3 min 51 s, 4 cores). Best in both: **rule A** = the rule of the first part of this file (turn S > B_3 > F_3 > B_2 > F_2, straight S > B_2 > F_2 > B_3 > F_3). `src/search_killr_full.py`, logs `search/full10.log`, `search/full12.log`.
- Levels of O (turn), O and P (straight), all 11³ combinations at K = 12 for rule A: 275 combinations share the best value (O between the F_3/B_3 pair and the F_2/B_2 pair after a turn; O at the bottom on a straight run). `src/search_killr_levels.py`. **Correction (referee 12):** in that scan the level of P was not actually varied: `pt_kill3r.c` read the rank of P out of bounds and got 0 for every setting. After the fix (JOURNAL Entry 27): P below S (levels 0–8) gives the same automaton, as it must, since S and P are the only classes when one axis has been used; P tied with or above S is worse (K = 12, rule B: 4.390134 against 4.374677). So P = 0 stands. All other numbers in this file were produced with P = 0 and are unchanged by the fix (outputs compared before/after at K = 12 and 16 for rules A and B: identical).
- **The ranking changes with K.** Best 3000 pairs of K = 12 re-run at K = 14, best 24 of those at K = 16 (`src/search_killr_rerank.py`, logs `search/rerank14-3000.log`, `search/rerank16.log`): from K = 14 on the best is **rule B**: turn S > F_2 > B_3 > F_3 > (O) > B_2, straight as in rule A. `KILLR="9 7 1 3 5 4 9 5 7 1 3 0 0"`.

| K | rule A: states / growth | rule B: states / growth |
|---|---|---|
| 12 | 22,327 / 4.373643 | 25,866 / 4.374677 |
| 14 | 284,883 / 4.354618 | 334,017 / 4.352630 |
| 16 | 3,854,007 / 4.342382 | 4,520,222 / 4.338400 (exact CW: ≤ 26082641413/6012041948 = 4.3383997715) |

Float λ* at K = 16, q = 1.79: rule B 0.93520 (rule A: 0.93398 at q = 1.78). Limits of the search: pairs outside the best 3000 at K = 12 were not tried at K = 14; rank strings with more context (e.g. the length of the straight run) were not tried.

## K = 18 with rule B (cloud container, 4 cores, 15 GB)
| step | program | result |
|---|---|---|
| automaton | `pt_kill3r` (`KILLR="9 7 1 3 5 4 9 5 7 1 3 0 0"`, `zd 3 18`, `DUMP`) | 63,450,713 states, 234,160,709 transitions, 4 min 14 s; degrees 0: 196244, 1: 1668665, 2: 6351489, 3: 15589524, 4: 25117192, 5: 14527598, 6: 1 (root); dump 1.68 GB, not stored |
| soundness test [verified] | same, `VALN=11` | every free walk of length ≤ 11 accepted; c_n = 6 30 150 702 3222 14358 64014 281454 1238478 5407614 23623422 |
| float scan [heuristic] | `w_check` `WSCAN="1.78 1.80 3 0.92 0.95"` (21 min) | λ*(q) = 0.938366, 0.938364, 0.938161 at q = 1.78, 1.79, 1.80 |
| rigorous ξ bounds | `ssm/xi_bounds.py 15/16 179/100 6` | P_1 = 217846607611; P_d = ⌈1.00002·P⌉ for d ≥ 2: 244140028823, 251692560454, 253950311747, 254202803822, 254202803822 |
| two-value families j = 1..4 | `ssm/sym_check.py 15/16 179/100 P_2/2^40 … P_5/2^40` | SYM18LINE |
| exact certificate [verified: u128 check on all 63,450,713 states] | `w_check` `WCERT` | **PASS** at λ = 15/16 = 0.9375, q = 179/100; max ratio 0.999386670 against θ = 1 − 2⁻²⁰ (83 s) |
| control λ = 939/1000 | same with its own ξ bounds | **FAIL** as expected, max ratio 1.000487 |

Logs: `results/z3-recency-2026-12-07-logs/k18/`. Unweighted growth at K = 18 was not computed (the dump run skips it).
