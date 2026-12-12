# Referee 13: the recency-frame rule with one rank per position on Z^d, d ≥ 3 (2026-12-07)

Fresh referee (Claude, checker session 13). I wrote none of the material. Read: `notes/kill-rule-zd.md` (Prop. 1, Lemmas 0, A, B, T, 5.4′, §5, Cor. C), JOURNAL Entries 24–28, `paper/draft.tex` §§2–5 (Lemma 2.1, Def. 2.2, Thm 2.3, Remark 2.4, Lemma 2.5, Lemma 3.1, Lemma 3.2, Thm 4.1, Def. 5.1, Lemma 5.2, Cor. 5.3, Lemma 5.4), and the lead's summary `results/zd-recency-2026-12-07.md`. Numbers of my independent re-run: `results/indep-zd-recency-check-2026-12-07.md`. I opened none of the lead's programs or logs until all my own automaton and certificate numbers were in; after that I read only the certain-kill part of `src/pt_kill3d.c` (§7) and the lead's P files.

Tags as in the repo: [proved] = argument checked here in full; [verified] = computation with stated range; [sketch], [heuristic], [literature].


## 0. Verdict

**HOLDS for every d ≥ 3, with [HC] §§2–5 taken as given.** I found no gap and nothing that works on Z³ but fails for d ≥ 4. Each step below is marked holds / gap / wrong.

| step | verdict |
|---|---|
| 1. Recency-frame rule with an arbitrary rank per position is an admissible order rule for [HC] Thm 2.3 (via a refinement, Lemma 0), every d ≥ 3 | **holds** [proved] |
| 2. R2 "certain kill" over the stored, trimmed history is sound (Lemma B), including j = 1 and contexts dropped by trimming, every d ≥ 3 | **holds** [proved] |
| 3. Trimming (Lemma T) is a consistent, B_d-equivariant trimming map, every d | **holds** [proved] |
| 4. Lumping by B_d (Lemma A, Remark 3) | **holds** [proved] |
| 5. Corollary C ⇒ [HC] Cor 5.3 applies to the Z⁴/Z⁵/Z⁶ automata | **holds** [proved], given steps 1–4 |
| 6. The automata, certificates and controls of `results/zd-recency-2026-12-07.md` | reproduced by the independent chain, see `results/indep-zd-recency-check-2026-12-07.md` |

Most important point (not an error in the certificate): **the lead's spec line "brute-force a_n = c_n" is false for this rule class and should not be written as an expected property.** On Z⁵ (K = 14) a_9 = 321,184,730 > c_9 = 321,059,450, with 0 soundness violations; this is exactly what notes §5 predicts (a kill whose context lies before the stored suffix, or before the walk's start, is dropped unless certain, so only a_n ≥ c_n). The correct checks are u_n = a_n (lumping), a_n ≥ c_n, and 0 rejected free children. Second: for these three rank strings the certain-kill table is the same as the table computed with no extensions at all, so the agreement of the two automata does not exercise the d ≥ 4 extension logic; I therefore checked that logic separately (own table, `test_ctx`, and a reading of the lead's `certain()`, §§2.7, 7). Third: the claim "the test is exact" in §5 needs one qualifier (§2.6). None affects validity.

## 1. Step 1: the rule is an admissible order rule on Z^d (d ≥ 3)

Rule (notes §5): at v_i (i ≥ 1), history s_1 … s_i, recency list d_1 = s_i, d_2, …, d_r (most recent step on each further axis, with its sign); classes S = {d_1}, F_k = {d_k}, B_k = {−d_k} (2 ≤ k ≤ r), U = directions on the d − r unused axes (named O if r ≥ 2, P if r = 1); flag turn (i ≥ 2, s_{i−1} ∦ s_i) / straight (i = 1 or s_{i−1} = s_i). A rank string gives an integer to each class in each context: 2d integers for the turn block (U only, since r ≥ 2 there) and 2d + 1 for the straight block (O and P separately). The layout "S F2 B2 … Fd Bd U | S F2 B2 … Fd Bd O P" is exactly this, for every d.

- ρ_w depends only on the step string of w, so on the walk. It is defined on N(v_i) minus the back neighbour; the back neighbour (class −d_1) gets no rank, which never matters because a walk through it is not self-avoiding. **[proved]**
- Ranks may tie (here only P with F_2 in the straight blocks, which never co-occur: P needs r = 1, F_2 needs r ≥ 2; and the forced tie inside U). Lemma 0 needs nothing about ties: any refinement π (order by decreasing rank, break ties by a fixed enumeration of Z^d) is a total order on N(v_i) for every walk with i ≥ 1, depends only on the walk, and a strict kill of ρ is a kill of π. So T⁺_π(v) ⊆ T^ρ(v) and [HC] Thm 2.3 / Lemma 2.5 / Thm 4.1 are applied to π verbatim. I re-read Thm 2.3 and Lemma 2.5: G arbitrary finite, π_w arbitrary (may depend on the whole walk, not on σ); Lemma 2.5 uses only that kills are read off adjacencies and order comparisons, which restrict to finite induced subgraphs. No dimension enters. **[proved]**
- Orientation: [HC] Def 2.2(c) kills when π(v_j) < π(v_{i+1}); "higher rank = earlier" makes ρ(v_{i+1}) < ρ(v_j) ⇒ π(v_j) < π(v_{i+1}). Consistent with the code convention (kill iff rank(exit) < rank(new direction)). **[proved]**
- B_d-invariance (Prop. 2(a)): the recency list, the classes and the flag are defined from equality of axes, signs and order of occurrence, so they commute with signed permutations, for every d. **[proved]** (Invariance of the rule is not needed for validity, only for the invariance of the rejection predicate in step 4.)
- With one rank per position, all co-occurring classes of the three rank strings have distinct ranks (checked by hand for all six blocks), so Prop. 2(b) applies: the only ties are inside U. Irrelevant for validity.

Wording point 1: the flag definition does not cover s_{i−1} = −s_i; such walks are not self-avoiding, so any convention will do, but the definition should say so (or define the rule only on self-avoiding walks, which is all [HC] §2 uses).

## 2. Step 2: certain kills are sound for general d, including j = 1 and trimming

Lemma B quantifies over all self-avoiding histories h ending with the stored steps u_0 → … → u_j. The true history of a walk w ∈ T^ρ is one of them, so R2 ⇒ strict kill of w·u at i = n − L + j, and 1 ≤ i ≤ (n + 1) − 2 because 1 ≤ j ≤ L − 1. This is dimension-free. What is d-dependent is the claim that the finite enumeration in the code is the full set of contexts of such h. I checked it from scratch:

2.1 **Recency list of h at u_j.** Let t_1 … t_j be the stored steps and r the number of axes they use. Every step of h after u_0 is stored, so the recency list of h at u_j begins with the recency list of t_1 … t_j (same axes, same order, same signs). The remaining entries are the axes not used by t_1 … t_j that h used before u_0, in order of last use, with the sign of the last use: a sequence of m distinct unseen axes with signs, 0 ≤ m ≤ d − r. So every true context is (stored list) + (extension), and the extension is one of the finitely many enumerated. Note that "unseen" is relative to t_1 … t_j only, not to the whole stored string (an axis used by t_{j+1} … t_L may still be in the extension); the checker's code recomputes r per j (`rec_push` inside the j-loop), as it must. **[proved]**

2.2 **Flag.** j ≥ 2: determined by t_{j−1}, t_j. j = 1: h has no step before u_0 (i = 1, straight, m = 0), or a previous step s with s ≠ −t_1; either s = t_1 (straight; t_1's axis is seen, so the extension is untouched, any m ≥ 0) or s ⊥ t_1 (turn; s is on an axis unseen in t_1 and is the most recent use of it, so it is the first extension entry, m ≥ 1). This is exactly the list in notes §5, and it is d-free. **[proved]**

2.3 **O versus P.** In the straight block the unused class is P iff the full history has used one axis; for the hypothetical h that is r + m = 1. The code uses `nused = r + m`. For d ≥ 4 this matters at j ≥ 2 on an initial straight run (r = 1) with m ≥ 1, where the class is O, not P. **[proved; code read]**

2.4 **Classes of x (exit) and y (new direction) in a hypothetical context.** Seen directions keep their class (S, F_k, B_k, k ≤ r). A direction on an unseen axis is F_{r+p} / B_{r+p} if its axis is the p-th extension entry (sign equal / opposite), U if not in the extension. The pointwise stabiliser of t_1 … t_j in B_d (signed permutations of the unseen axes) maps the set of compatible contexts onto itself, so the certain-kill predicate depends only on the orbit of (x, y) under it: x, y seen (fixed); one seen, one unseen (one orbit); both unseen on the same axis (then y = −x); both unseen on different axes (one orbit of ordered pairs, for any number ≥ 2 of unseen axes). So the table key (context, r, class of x, class of y, same-axis flag) is complete for every d; for d = 3 the last case cannot occur after a turn (one unseen axis), for d ≥ 4 it can, and the key covers it. **[proved]**

2.5 **Trimming.** R2 reads only the stored suffix; whatever trimming dropped is simply part of the unknown prefix, which the quantifier covers. Dropping more never hurts soundness (Remark (2) of §2.2). **[proved]**

2.6 **"Exact" (notes §5) needs a qualifier.** The realisation by one leg per extension axis shows that every enumerated context is the context of some self-avoiding history ending at u_j. It need not be compatible with the rest of the stored string: e.g. the straight context at j = 1 needs the vertex u_0 − t_1, and the stored steps +e_1, +e_2, −e_1, −e_1, −e_2 reach u_0 − e_1 = u_0 − t_1. So the test is exact for the predicate R2 as defined (quantifier over histories ending at u_j), not "rejects every step that is a kill for every walk with this stored suffix". Only soundness is used, so this changes nothing; the sentence should say which exactness is meant. (`test_ctx`, which requires the whole prefix·σ to be self-avoiding, found no exactness gap in its range for the three rank strings, so the distinction did not bite there.)

2.7 **Independent computations behind step 2** (details in the results file):
- my own Python computation of the certain-kill table from explicit concrete histories (one representative stored string per (context, r), all extensions as concrete axes and signs, my own recency code; `src/indep/zd_check/logs/referee13-ck_own.py`): equal to the checker's table on all 182 / 358 / 618 realisable entries for the Z⁴ / Z⁵ / Z⁶ rank strings;
- an observation on robustness: for these three rank strings the table is unchanged if the extensions are ignored altogether, or if the j = 1 turn contexts are dropped (the checker's deliberately unsound mutants MUTANT2 / MUTANT1 give the identical table). The reason is the shape of the ranks: in each block F_2, B_2 sit at the bottom and the classes an unseen direction can take (U, F_k, B_k for k > r) never straddle the rank of a seen exit or seen new direction that matters. So the d ≥ 4 extension enumeration, while correct, is not load-bearing for these three certificates;
- `test_ctx` (table against real histories) and brute force at K = 4, 6, 8, 14/16 and random long walks: no soundness failure (results file).

## 3. Step 3: Lemma T for general d

q_k(n) = (n − k) + ‖v_n − v_k‖₁; q_{n−1}(n) = 2 ≤ K; q_k(n+1) − q_k(n) ∈ {0, 2}; so k*(n+1) ≥ k*(n) and τ(s·e) = τ(τ(s)·e); the ℓ¹ norm is B_d-invariant. Nothing depends on d. The stored length L satisfies L + ‖u_L − u_0‖₁ ≤ K with ‖u_L − u_0‖₁ ≥ 1, so L ≤ K − 1. **[proved]** (The checker's key packing, 4 bits × 15 steps = 60 bits at K = 16, fits for d ≤ 7.)

## 4. Step 4: lumping by B_d

Rej(σ, e) = R1 ∨ R2 is B_d-invariant (stored vertices and adjacencies are mapped, the class codes and the flag are invariant, the table is a function of invariant data), τ is equivariant (Lemma T), so Lemma A applies with H = B_d: Σ(w) = [τ(s)] is well defined, M does not depend on the orbit representative, the children of w inject into the transitions out of Σ(w), and no transition enters the root. The stabiliser shortcut (one representative direction per unused axis of the stored string, with multiplicity) is valid for every d because the pointwise stabiliser of σ is exactly the group of signed permutations of the axes unused by σ (Remark (3)). The lead's canonical form (first use) and the checker's (most recent use) are both complete invariants of B_d-orbits of step strings, and the two programs agree on state and transition counts and degree histograms. **[proved]**

## 5. Step 5: the certificate statement

Corollary C + [HC] Cor 5.3: P_d ≥ α_{λ,q}(d) for all degrees of non-root states (≤ 2d − 1, since the back step is always R1-rejected) and an integer x > 0 with P_{deg s}(M′x)_s ≤ θ x_s, θ = 1 − 2⁻²⁰, give the hypothesis of [HC] Thm 4.1 at every v (translation invariance is built into step strings), hence SSM on Z^d for all activities ≤ λ. q = 93/50, 19/10, 48/25 lie in (1, 2) as Thm 4.1 requires. [HC] Lemma 3.2 (two-value reduction) is stated and proved for every d ≥ 2, so it covers degrees up to 11. **[proved, given [HC]]**

What this rests on: [HC] §§2–5 (Thm 2.3, Lemma 2.5, Lemma 3.1, Lemma 3.2, Thm 4.1, Cor 5.3), which I re-read but did not re-referee in full (two earlier AI referee passes, no human); notes Lemmas 0, A, B, T and Cor. C, checked here for general d; and the computations.

## 6. Other remarks (no effect on validity)

- Prop. 2(c) is stated for d = 3 only, correctly. For d ≥ 4 the squares at v_i that escape in both orientations are those spanned by two directions on unused axes, which exist whenever r ≤ d − 2, i.e. also after turns; together with the 2-step rule's O-squares (notes §4) this is where d ≥ 4 leaves slack, not a validity issue.
- The lead's summary says S "on top (9 or 19, the value does not matter once it is the largest)": correct: only the order of the ranks within a block enters (kill iff rank(exit) < rank(new direction)), so any value above all others gives the same rule, tree and automaton.
- Lemma A's hypothesis that 𝒯(v) is closed under prefixes is unused (as the earlier referee noted).

## 7. Reading of the lead's certain-kill test (after my own numbers were in)

Because, for these three rank strings, the certain-kill table does not change when the extensions are ignored (§2.7), exact agreement of the two automata does **not** by itself show that the lead's program handles extensions correctly in general. So, after all my Z⁴–Z⁶ automaton and certificate numbers were in, I read the relevant part of `src/pt_kill3d.c` (`rnkR`, `certain`, the R1/R2 loop and the KILLRD parsing; nothing else):
- `certain(st, m = j, b, c)` computes the unseen axes from t_1 … t_j only, enumerates every ordered sequence of distinct unseen axes with signs (length 0 … d − r), adds the optional extra step t_1 only when j = 1, and evaluates the rank inequality on each concrete history with `rnkR`. This is a literal implementation of Lemma B's quantifier for this rule, valid for every rank string and every d; it is not tuned to these strings. **[checked, one reading]**
- `rnkR`: S, F_k = R[2k − 3], B_k = R[2k − 2] from the recency scan, U = turn-block U or straight-block O when ≥ 2 axes are used in the concrete history, else P = RKR[4d]. Matches the layout and §5. **[checked]**
- R2 loop over 1 ≤ j ≤ L − 1 with u ∼ u_j, exit b = s[j], new direction cd; R1 before it. Matches. **[checked]**
- The file header keeps the pt_kill3r.c header ("k ≥ 3 share the F3/B3 ranks", "13 integers") below a line saying so; harmless, but a reader could be misled.
I did not read the trimming, canonical form, stabiliser shortcut, VALN or `w_check.c`; those are covered by the exact agreement of states, transitions and histograms and by my own certificate.

## 8. Computations behind this report (details: `results/indep-zd-recency-check-2026-12-07.md`)

- Independent chain (`src/indep/zd_check/`, written earlier by another checker from the mathematics): Z⁴ K = 16, Z⁵ K = 14, Z⁶ K = 14 automata agree with the lead's in states, distinct transitions and degree histograms; exact certificates PASS with the checker's own P_d (Arb branch and bound on [HC] Lemma 3.2): max ratios 0.999787163 / 0.998948183 / 0.998677471; controls 0.5565 / 0.3925 / 0.3035 fail (exact-integer CW lower bounds 1.000491 / 1.001083 / 1.001543). **[verified]**
- Soundness: brute force with full history, 0 rejected free children: n ≤ 10 / 9 / 8 at the certified K, and at K = 4, 6, 8; 20,000 random free walks of length ≤ 500 per case (my own free-walk code) at the certified K and at K = 6; `test_ctx` up to 3.9·10⁹ real histories (Z⁴); my own Python table equal to the checker's. **[verified, in these ranges]**
- a_n ≥ c_n with strict inequality first at n = 10 (Z⁴, K = 16) and n = 9 (Z⁵, K = 14); at K = 18 (no trimming for n ≤ 9) Z⁵ has u_n = c_n for n ≤ 9, so the excess comes from trimming. Expected (notes §5).

## 9. Points for the lead (none changes a verdict)

1. Replace "brute-force a_n = c_n" in the spec of `results/zd-recency-2026-12-07.md` by "u_n = a_n, a_n ≥ c_n, 0 soundness violations" (§0).
2. Notes §5, "so the test is exact, not only sufficient": add "for the predicate R2 as defined (histories ending at u_j); a context may be incompatible with the later stored vertices" (§2.6).
3. Notes §5 definition of the flag: say that s_{i−1} = −s_i does not occur (self-avoiding walks) (§1).
4. When a future rank string is certified, note that agreement of two automata only tests the extension logic if the table differs from the extension-free table; a one-line check (`logs/referee13-ckdump.c` with and without `-DMUTANT2`) tells.
5. Z⁴ control margin is 4.9·10⁻⁴ (smaller than for Z⁵, Z⁶ at ~10⁻³) but clear.

## 10. Status line I would accept

SSM for the hard-core model on Z⁴ for every λ ≤ 139/250 = 0.556, on Z⁵ for λ ≤ 783/2000 = 0.3915, on Z⁶ for λ ≤ 121/400 = 0.3025: **[verified: exact certificates reproduced by two independent program chains with independent per-node bounds; covering lemma (notes Lemmas 0, A, B, T, Cor. C) holds for every d ≥ 3 by this referee]**, resting on [HC] §§2–5. AI referees only; no human has read the notes.
