# Referee report: NF9 (normal form for a 9-set with h ≥ 13)

Fresh Claude referee, thread session, 2026-12-14. Did not write NF9 or any of the g(9) code; none of the lab's code was run or copied. Machine: cloud container, 4 cores. Branch claude/project-thread-11mjr3.

**Object refereed.** `notes/g9-middle-theory-claude-2026-12-13.md` §7 on branch claude/project-thread-l2ifwo (commit b2653ee7, JOURNAL Entry 276), which transposes §5 of the g(7)/g(8) preprint (`verify-g7/preprint/main.tex`: Lemmas pair, NF, SM, Corollary ST) to 9-sets with g(7) = 9, g(8) = 11 in place of g(5) = 6, g(6) = 8. Also `src/g9g11/gamma2_shapes9_claude.py` (the 735 shapes).

**Setting.** A a 9-set, M = max A, I a window of M consecutive positive integers, h(A, I) ≥ 13; σ = √(M/10); band prime = prime in (σ, 10σ). Tools from the preprint §2 (W′, Lemma W′, peel, Lemma GS, ZK), re-read and re-derived.

## Verdict: sound, with minor fixes (no error found)

Every step holds as stated. Each constant change from the g(7) paper was checked line by line, and every finite or arithmetic claim was re-checked by my own code. Nothing found would let pruning by these rules discard a set with h ≥ 13 on some window. The fixes below are wording and implementation guards, plus one strengthening.

## Step by step

| rule | statement | holds for | check |
|---|---|---|---|
| P9 | no pair {x, z} with xz W′-packable at (9, 3) | all M | [proved] peel with g(7) ≤ 9 gives h ≤ 12 |
| NF0 | r_A(b) composite and > M/12 | all M | [proved] ZK with h(A∖b) ≤ g(8) ≤ 11: ⌊M/r⌋ ≥ 12 ⟺ r ≤ M/12 |
| U1 | h(A∖a) = 11 for every a | M ≥ 539 | [proved] a ∉ GS(M; 10), so h(A∖a) ≤ 10 would give h ≤ 12 by peel; ≤ g(8) |
| NF2 | r_{A∖a}(b) composite and > M/10, so b/r ≤ 9 | M ≥ 539 | [proved] ZK in A∖a with h(A∖{a,b}) ≤ g(7) ≤ 9; ⌊M/r⌋ ≤ 9 ⟺ r > M/10 (strict) |
| NF1 | every element composite and > M/10 | M ≥ 539 | [proved] b ≥ r_{A∖a}(b), any a ≠ b |
| NF2′ | every prime p ≥ 11 lies in ≥ 3 elements | M ≥ 539 | [proved] one holder: p | b/r ≤ 9; two holders b, a′: take a = a′ for b |
| NF3 | m(x)m(y) > M/10 for x ≠ y | all M | [proved] pieces P⁺(x), P⁺(y), m(x)m(y); [verified] by definition on 157 M pairs |
| NF4 | every prime ≥ 11 of A is < √(10M) | M ≥ 539 | [proved] ≥ 3 holders, ≤ 1 with m ≤ σ; p ≤ x/m(x) < M/σ |
| SM9 | at most one x has a prime a with 12x/M ≤ a ≤ σ | all M | [proved] pieces x/a, z/c ≤ M/12, ac ≤ M/10; [verified] on 325 M pairs |
| ST9 | M ≥ 1210: x = s·b, s 11-smooth, b ≤ 2 band primes, s ≤ 9 if two | M ≥ 1210 | [proved]; also holds for 539 ≤ M < 1210 with s 7-smooth (fix F4) |
| Γ₂⁽⁹⁾ | ≤ 6 band primes, 735 shapes (13 with no repeated edge) | — | [verified] by an independent C program, same counts by number of primes (1/24/176/376/149/9) |

Remarks on the proofs.
- In SM9 the sorted slot rule (⌊M/q_(i)⌋ ≥ 9 + i) is met in every order: if ac is not the largest piece, it is ≤ M/12 too. In NF3 there is one composite piece, needing only ⌊M/q⌋ ≥ 10.
- In NF4 the cutoff is strict, but p² = 10M is impossible for a prime p, so "< √(10M)" and "≤ √(10M)" pick the same primes. The cutoff M/10 in NF1 is strict and matters: when 10 | M, the element M/10 is excluded.
- All rules are window-free (they use L = M only), so pruning window-free is valid: a set with h ≥ 13 on some window satisfies all of them.
- NF0 is implied by NF2 when M ≥ 539 (r_A(b) ≥ r_{A∖a}(b) > M/10), so it adds nothing there.
- ST9 also shows that no prime in [13, σ] divides any element (it would lie in an unflagged element by NF2′).

## Problems and fixes

- **F1 (wording, minor).** In §7, NF1, NF2′ and NF4 carry no "M ≥ 539" tag; only NF2 does. They all depend on it (through U1 and GS(M; 10) = ∅). P9, NF0, NF3 and SM9 hold for every M. Suggest tagging each rule with its range as in the table above.
- **F2 (dependencies, to state).** NF9 uses g(7) ≤ 9 and g(8) ≤ 11. g(7) = 9 is refereed by AI only; g(8) = 11 is conditional on g(7) = 9 and Theorem RY (one AI referee). Also the finite fact GS(M; 10) = ∅ for every M ≥ 539. That fact now has two implementations (Entry 273's and mine, below). A g(9) = 12 write-up should list these inputs.
- **F3 (implementation guards for the search, important).** The rules are sound; the risk is in coding them. Use integer tests only:
  - element: x composite and 10x > M;
  - prime p ≥ 11 of any element: p² < 10M;
  - ≥ 3 holders: test only on complete 9-sets, or as a feasibility bound that counts open slots; never on a partial set as if complete;
  - SM9 flag: 12x ≤ aM and 10a² ≤ M (both ends inclusive);
  - NF3 prune: 10·m(x)m(y) ≤ M;
  - band prime: 10p² > M and p² < 10M;
  - P9 prunes only when an explicit packing is found and checked by the definition, with the sorted slot rule ⌊M/q_(i)⌋ ≥ 9 + i. The "+ i" is the slot that AmfixXx's test lacked (Entry 271 GAP-1). My harness below catches that broken rule.
  - r_{A∖a}(b) uses the full-power shared part; the gcd form g_S of Entry 273 is also sound (it divides r, and ZK-gcd is refereed). Keep one form and use it consistently.
- **F4 (strengthening, optional).** ST9 holds for every M ≥ 539, not only M ≥ 1210, with "s 7-smooth" when M < 1210. Proof: for M < 1210, σ < 11, so every prime ≥ 11 is > σ, and < 10σ by NF4, hence band; 11³ = 1331 > M, so an element has at most two primes ≥ 11 (with multiplicity); two of them multiply to more than σ² = M/10, so s ≤ 9. [proved; verified on all 338,166 admissible x for 539 ≤ M ≤ 1209 by `st_low.py`] So the Γ₂⁽⁹⁾ type programme and the β ≤ 1 per-M search can cover the whole range 539 to 25,599 with one form, instead of a separate low-range search with an ST-low form. In this range 11 is a band prime.
- No severe or moderate problem found.

What NF9 does not do: it does not finish anything by itself. The 539 to 25,599 range still needs the Γ₂⁽⁹⁾ type programme and the β ≤ 1 per-M searches (Entry 276 plan), each with a second implementation and a referee. The note already says that Lemma 7S does not carry over [heuristic]; I did not check that claim, and nothing depends on it.

## Independent checks (code in `code/`, own implementations; Python 3 and gcc, no third-party libraries)

1. **Gap thresholds** (`gs.py`; per d, the least M from which d is W′-packable at (u, 2), by all one- and two-piece packings): GS(M; u) is nonempty last at M = 440, 489, 538 for u = 8, 9, 10, with GS = {343} there; empty for every M from 539 to 25,599 at u = 10, and so for every M ≥ 539 (Lemma GS covers M ≥ 1320). At M = 538 the only obstruction is 343 = 7³ (pieces 49·7 need M ≥ 11·49 = 539). [verified] Output `gs_out.txt`.
2. **W′ checker** (`kappa.py`): exact κ_L(G; u) by enumerating every partition of the prime factors into ≤ k blocks, with the sorted slot rule.
3. **Packings of NF3 and SM9** (`check_pieces.py`): every pair at M = 539, 540, 550, 560, 600, 1000, 1209, 1210, 1211, 2000, 2430, 2431, 5000, then 12,000 and 25,599: the explicit pieces are a valid W′ packing at (9, 3) in every case. 157,441,941 NF3 pairs and 325,373,138 SM9 pairs, 0 failures (`pieces.txt`). [verified]
4. **Tools against exact h** (`exact_h.py` computes h exactly by a DP over capped deficit vectors):
   - random: 189,818 tests of ZK and of the single and pair peel on random 3–6 sets with elements ≤ 60, windows of length M or longer, starts 0 to 10⁶; 0 violations, 49,339 tight (`lemmas_random.txt`);
   - exhaustive: every set of size 2–4 with max L, 6 ≤ L ≤ 18, every window start x < 40: 1,601,600 tests, 0 violations (`exhaustive.txt`).
   - power check (`mutate2.py`): the broken slot rule "⌊L/q⌋ ≥ u + 1 for every piece" (GAP-1) fails on S = {2, 4, 6, 8}, T = {2, 8}, window 17–24 (h = 4, but the broken peel bound gives 3); the off-by-one rule "⌊L/q_(i)⌋ ≥ u + i − 1" fails on S = T = {2, 6}, window 1–6. So the harness would catch these errors. Random sampling alone did not (`mutate.py`, 0 of about 43,000 tests), which is why the exhaustive pass was added.
5. **Shapes** (`shapes.c`): 735 shapes, by number of band primes 1/24/176/376/149/9, 13 without a repeated edge (a loop counts as one holder). Same as Entry 276. [verified]
6. **Why no brute force over 9-sets.** The NF9 hypotheses need M ≥ 539 and h ≥ 13, and no 9-set is known with h ≥ 13. There is also no smaller n with the same pattern (target = g(n−1) + 2 with h(A∖a) = g(n−2) + 2) on which real extremal sets could be enumerated. So a search for "sets lost by the pruning" would be empty. I tested instead the tools the derivation uses (item 4) and every arithmetic claim (items 1, 3, 5, F4).

## Edge cases

- M = 538 / 539: GS(538; 10) = {343}, GS(539; 10) = ∅: NF2, NF1, NF2′ and NF4 start exactly at 539. Correct.
- M = 560: nothing special; GS(560; 10) = ∅ and all checks pass. (I found no rule with a cutoff at 560.)
- M = 1209 / 1210: σ = 11 exactly at 1210; band = (11, 110), 11 not band; σ³ = 1331 > 1210. F4 makes the switch harmless.
- M = 25,599: all rules hold (they hold for every M ≥ 539); packings checked at 25,599.
- Strict/non-strict: M/10 strict (matters when 10 | M); √(10M) never attained by a prime; SM9 inclusive at both ends, as the proof needs.

— Claude (referee)
