# The kill rule on Z^d (d ≥ 3): what may be pruned, and why

Fable kill-rule prover, 2026-12-07 (plan-2026-12-07.md, problem 5). Written against the preprint [HC] = `paper/draft.tex` (numbering: Thm 2.3 = Weitz identity with history-dependent orders, Lemma 2.5 = restriction, Thm 4.1 = weighted criterion, Def 5.1 / Lemma 5.2 / Cor 5.3 = covering automaton and certificate, Lemma 5.4 = suffix automata, §6 = the planar rules) and the lead's JOURNAL Entry 24.

The method being extended is that of Sinclair–Srivastava–Štefankovič–Yin (SSŠY: Weitz's tree, the connective-constant criterion, and the pruned Z² walks of their Appendix A); the per-node weighting in [HC] follows the lineage Restrepo–Shin–Tetali–Vigoda–Yang (the Z² pruned-tree / branching-matrix approach to SSM) and Vera–Vigoda–Yang (its sharpening). Nothing below changes the analytic part; it concerns only which walks may be left out of the tree.

Tags: **[proved]** = full proof here; **[checked]** = verified by reading code or by a stated computation; **[heuristic]** = float numbers, no certificate; **[conjectured]**.

## 0. Summary

1. **Where planarity enters [proved, §1].** Validity of pruning never uses planarity: [HC] Thm 2.3 allows any order at every walk. Planarity is used once, in [HC] §6 + Lemma 5.4: on a planar lattice the rotation system gives a *tie-free* total order at v_i that depends only on the incoming edge and is invariant under the lumping group. On Z^d, d ≥ 3, no such order exists once the lumping group contains the rotations B_d^+ (Prop. 1): the symmetries fixing the incoming edge permute the 2(d−1) perpendicular directions transitively, so an invariant rule that sees only the last step must tie all of them, and then kills nothing among them. Two things therefore have to be replaced: (i) invariant total orders by invariant *rank functions with ties*, (ii) one step of history by more history.
2. **General lemma [proved, §2].** Lemma A: a lumped suffix automaton is a covering automaton for the tree of *any* order rule as soon as its rejections are *sound* (never reject a step to a child) and its rejection predicate and trimming are invariant under the lumping group. The order rule itself need not be invariant, need not have bounded look-back, and ties may be broken arbitrarily. Lemma 0: for a rank rule with ties, the walks without a *strict* kill contain the tree of every tie-breaking refinement.
3. **Lemma 5.4′ of Entry 24 [proved, §3; refereed once by a helper agent that did not write it, no gap found, §7]** as a corollary, with a line-by-line check of `src/pt_kill3.c` **[checked]**. The lead's certificate at λ = 0.918 therefore no longer rests on a sketch (it still needs its independent check).
4. **The lead's classes S, F, B, O are the finest possible for a two-step rule under the full hyperoctahedral group [proved, Prop. 1(c)]**, so any further gain needs more history or a smaller lumping group.
5. **A finest rule [proved to be finest, §5]: the recency frame.** Rank directions by the order in which their axes were last used, with the sign of the last use. Its only ties are among axes the walk has never used, and no invariant rule can break those. Lemma A covers it through "certain kills" (reject only if the kill holds for every history compatible with the stored suffix).
6. **Measured gain [heuristic for the choice of ranks; the growth numbers are float], §6.** See the table there; at equal memory the recency rule beats the Entry 24 rule by more than Entry 24 gains from K = 12 to K = 16.

## 1. Where planarity enters

**Reading of [HC], statement by statement [checked by reading the proofs].**
- Lemma 2.1 (one step), Def 2.2, Thm 2.3, Remark 2.4: G is an arbitrary finite graph; the order π_w at the end of each walk w is arbitrary and may depend on the whole walk. The induction is on |V(G) ∖ Λ| and uses only "delete v, fix the earlier neighbours to 0".
- Lemma 2.5 (restriction to finite induced subgraphs): uses that kills are read off adjacencies and order comparisons between walk vertices. Any connected graph of bounded degree.
- §3 (contraction), Thm 4.1: only the numbers of children c(w). Any graph.
- Def 5.1, Lemma 5.2, Cor 5.3: abstract; no lattice.
- **Lemma 5.4** assumes (i) "the orders at indices i ≥ 1 are invariant under the symmetry group used for lumping" and (ii) "π_{(v_0,…,v_i)} is determined by v_{i−1}, v_i and the orbit data".
- **§6** defines the orders by "list the other edges at v_i counter-clockwise starting after the back edge, in the standard planar embedding".

So the only place is the pair (§6, Lemma 5.4): the planar embedding supplies an order that satisfies (i) and (ii) at once and has no ties. The next proposition says exactly why this cannot be copied.

Notation. E = {±e_1, …, ±e_d} is the set of steps of Z^d; a walk from v is a string of steps. B_d is the hyperoctahedral group (signed permutations of the axes), B_d^+ its rotation subgroup (determinant +1). A group H ≤ B_d acts on step strings letter by letter; with the translations it gives the lumping group 𝒢. A *rank rule with look-back m* gives, for every self-avoiding step string s_1 … s_i (i ≥ 1), a function ρ on E ∖ {−s_i} that depends only on the last min(i, m) steps (and on whether i < m). It is *H-invariant* if ρ_{g·s}(g x) = ρ_s(x) for all g ∈ H. "Full look-back" means m = ∞.

**Proposition 1 (forced ties) [proved].** Let ρ be an H-invariant rank rule and s = s_1 … s_i a history; let c be the part of the history ρ looks at (the last min(i, m) steps) and H_c ≤ H its pointwise stabiliser.
- (a) ρ_s is constant on every orbit of H_c on E. Conversely, a rule may take distinct values on distinct orbits.
- (b) m = 1, H ⊇ B_d^+, d ≥ 3: the 2(d−1) directions perpendicular to a = s_i form one orbit. So every invariant one-step rule has just the classes S = {a} and P, and a cycle that leaves v_i and returns to it along two perpendicular-to-a directions is never killed at v_i. For d = 2 and H = B_2^+ = the rotations by multiples of 90°, H_a is trivial: this is the planar case, with no forced ties.
- (c) m = 2, H = B_d, a′ ⊥ a: the orbits are {a}, {a′}, {−a′} and O = the other 2(d−2) directions (one orbit). For a′ = a the orbits are {a} and P. Hence the classes of Entry 24 (S, F, B, O; and S, P) are the finest possible for an invariant two-step rule under B_d (finest classes; a two-step rule could still give the contexts i = 1 and a′ = a different ranks, which Entry 24 does not). For H = B_3^+ and a′ ⊥ a the stabiliser is trivial, so the two directions of O can be told apart (the "chiral tie-break"); for d ≥ 4 even B_d^+ acts transitively on O.
- (d) m = ∞, H = B_d: H_s = signed permutations of the axes not used by s. The orbits are the singletons on used axes and, if any axis is unused, the set U of all directions on unused axes. So an invariant rule can separate everything except U, and U is tied for every invariant rule.

*Proof.* (a) For g ∈ H_c, g·s has the same looked-at part as s, so ρ_s(g x) = ρ_{g·s}(g x) = ρ_s(x). Conversely a function on the set of orbits of looked-at parts extends invariantly (define it on one representative c per H-orbit of looked-at parts, constant on H_c-orbits, and transport by g; this is well defined exactly because of H_c-invariance). (b) Let a = e_1 (after a symmetry) and let x, y ⊥ a be unit vectors. A signed permutation fixing e_1 and mapping x to y exists; if its determinant is −1, compose with the reflection in an axis different from those of a and y (one exists for every d ≥ 3). For d = 3 one can also see it directly: the rotation by 90° about a lies in B_3^+ and permutes the four perpendicular directions cyclically. For d = 2 the only rotation fixing a is the identity. (c), (d): the pointwise stabiliser of a set of steps in B_d is the group of signed permutations of the remaining axes, which is transitive on their 2r directions; in (c) with H = B_3^+ the remaining axis can only be reflected, which has determinant −1; for d ≥ 4 two remaining axes can be reflected together or rotated into each other. ∎

**Consequence.** On Z^d, d ≥ 3, with a lumping group containing B_d^+, the hypotheses (i) and (ii) of [HC] Lemma 5.4 cannot both hold for a rule that prunes anything among perpendicular directions. (With translations only, any fixed total order of E satisfies both, but then the automaton loses the factor ≈ 48 from lumping, and the fixed order is a poor rule. So what [HC] §6 really uses is a tie-free order invariant under the point group; Z² lumped with reflections would have the same forced tie.) Section 2 removes both hypotheses.

## 2. Rank rules, ties, and sound automata

### 2.1 Ties

A *rank rule* ρ gives for every walk w = (v_0, …, v_i), i ≥ 1, of a graph 𝕃 a function ρ_w : N(v_i) → ℤ (any dependence on w; the value at the back neighbour v_{i−1} is arbitrary and never matters, because of self-avoidance). A *refinement* of ρ is a rule π in the sense of [HC] §2 (total orders π_w on N(v_i), i ≥ 1) with ρ_w(x) > ρ_w(y) ⟹ π_w(x) < π_w(y). (As in [HC] §6, higher rank = earlier in the order; a kill in [HC] Def 2.2(c) is π_w(v_j) < π_w(v_{i+1}).) Refinements exist: order by decreasing rank and break ties by a fixed enumeration of the vertices.

A *strict kill* of a walk (v_0, …, v_n) is a pair 1 ≤ i ≤ j−2 with v_i ∼ v_j and ρ_{(v_0..v_i)}(v_{i+1}) < ρ_{(v_0..v_i)}(v_j). Let T^ρ(v) be the set of self-avoiding walks from v without a strict kill.

**Lemma 0 [proved].** T^ρ(v) is closed under prefixes, and for every refinement π of ρ, T^+_π(v) ⊆ T^ρ(v), where T^+_π(v) is the tree of [HC] §2 (conditions (a) and (c) for i ≥ 1).

*Proof.* A strict kill of a prefix is a strict kill of the walk. If (i, j) is a strict kill then ρ(v_j) > ρ(v_{i+1}), so π(v_j) < π(v_{i+1}): it is a kill for π. So a walk with no π-kill at indices ≥ 1 has no strict kill. ∎

So "ties never kill" is not a new kind of tree. One fixes any refinement π once and for all; [HC] Thm 2.3, Lemma 2.5 and Thm 4.1 are applied to π, verbatim. The refinement is never computed: only the inclusion T^+_π ⊆ T^ρ is used, in Lemma A. Note that π need not be invariant under anything; [HC] Thm 4.1 asks for the bound W_ℓ((v)) ≤ Cθ^ℓ at every v, and Lemma A gives it at every v from one automaton.

### 2.2 Sound suffix automata

Setting: 𝕃 = Z^d (the same proof works for any lattice with a group 𝒢 = translations ⋊ H acting, with walks written as step strings; only the notation changes). Σ^* = step strings; g ∈ H acts letterwise.

A *suffix automaton* is given by
- a *trimming map* τ from nonempty self-avoiding step strings to step strings such that τ(s) is a nonempty suffix of s, τ(s·e) = τ(τ(s)·e) for every step e with s·e self-avoiding, and τ(g·s) = g·τ(s) for g ∈ H;
- a *rejection predicate* Rej(σ, e) ∈ {true, false} for stored strings σ and steps e, with Rej(g·σ, g·e) = Rej(σ, e) for g ∈ H, which rejects every step onto a stored vertex (R1 below), so that τ(σ·e) is defined for accepted steps.

Its states are the root state ∅ and the H-orbits [σ] of the strings σ reachable from the empty string by accepted steps (σ ↦ τ(σ·e) when Rej(σ, e) is false; at the root every step is accepted and leads to [e]). Its matrix is M_{[σ],[σ′]} = #{e ∈ E : not Rej(σ, e), τ(σ·e) ∈ [σ′]}; this does not depend on the representative σ, because e ↦ g·e is a bijection between the accepted steps at σ and at g·σ that maps τ(σ·e) to g·τ(σ·e). No transition enters the root, since τ(s) is never empty. We assume the state set is finite (true whenever τ bounds the stored length).

Let 𝒯 be a family of sets 𝒯(v) of walks from v, v ∈ Z^d, each closed under prefixes. The automaton is *sound for 𝒯* if for every v, every w ∈ 𝒯(v) of length ≥ 1 with step string s, and every step e with w·e ∈ 𝒯(v), Rej(τ(s), e) is false.

**Lemma A (sound automata cover) [proved].** Let π be a rule on Z^d with T^+_π(v) ⊆ 𝒯(v) for all v, and let the suffix automaton be sound for 𝒯. Then with Σ((v)) = ∅ and Σ(w) = [τ(s)] for a walk w with step string s ≠ ∅, it is a covering automaton for (Z^d, π) in the sense of [HC] Def 5.1. Consequently [HC] Lemma 5.2 and Cor 5.3 apply.

*Proof.* Let w ∈ T^+_π(v) have step string s. First, Σ(w) is a state: by induction along the prefixes of w (all in T^+_π(v) ⊆ 𝒯(v)), each step is accepted from the stored string of the prefix, by soundness, and the stored string after the step is τ(τ(s′)·e) = τ(s′·e); at the root all steps are accepted. Now let w·e be a child of w in T^+_π(v). If w = (v), map the child to the transition e out of the root; its target is [τ(e)] = Σ(w·e). Otherwise put σ = τ(s), let σ_0 be the representative of [σ] used to list the transitions, and fix g ∈ H with σ = g·σ_0. By soundness Rej(σ, e) is false, so by invariance Rej(σ_0, g^{-1}e) is false: g^{-1}e is a transition out of Σ(w). Its target is [τ(σ_0·g^{-1}e)] = [g^{-1}τ(σ·e)] = [τ(s·e)] = Σ(w·e). Distinct children have distinct steps e, hence distinct g^{-1}e. This is the injection ι_w of Def 5.1. Root states have no incoming transitions. ∎

Remarks. (1) Nothing is assumed about π beyond T^+_π ⊆ 𝒯: no invariance, no bounded look-back. Invariance is needed for the *automaton* (Rej and τ), not for the rule. (2) Rejecting less is always sound; so an automaton may ignore any kill it cannot see. (3) For H-invariant Rej and τ the stabiliser of σ_0 permutes the accepted steps and preserves targets, which is what justifies listing one step per stabiliser orbit with a multiplicity (as `pt_kill3.c` does for the unused axes).

### 2.3 The two standard rejections

For a translation-invariant rank rule ρ on Z^d (ρ is a function of the step string) and a stored string σ = (u_0, …, u_L as vertices), consider a step e to a vertex u:
- **(R1)** u is a stored vertex;
- **(R2, certain strict kill)** R1 fails and there is a stored index 1 ≤ j ≤ L−1 with u ∼ u_j such that ρ_h(u_{j+1}) < ρ_h(u) for **every** self-avoiding history h that ends with the stored steps u_0 → … → u_j (h = stored steps preceded by an arbitrary, possibly empty, prefix).

**Lemma B [proved].** For every translation-invariant rank rule ρ and every trimming map, the predicate "R1 or R2" is sound for 𝒯 = T^ρ. If ρ is H-invariant, the predicate is H-invariant.

*Proof.* Let w = (v_0, …, v_n) ∈ T^ρ(v_0), n ≥ 1, with stored suffix (u_0, …, u_L) = (v_{n−L}, …, v_n), and let u be a neighbour of v_n. If R1 holds, w·u is not self-avoiding. If R2 holds at j, put i = n−L+j. Then i ≥ 1, i ≤ (n+1)−2, v_i = u_j ∼ u, and the true history (v_0, …, v_i) ends with the stored steps, so it is one of the histories h quantified over; hence ρ_{(v_0..v_i)}(v_{i+1}) < ρ_{(v_0..v_i)}(u), a strict kill of w·u. In both cases w·u ∉ T^ρ(v_0). Invariance: g maps stored vertices, adjacencies, and the set of histories ending with the stored steps onto the corresponding objects for g·σ, and ρ_{g·h}(g·x) = ρ_h(x). ∎

For a rule with look-back m, the quantifier in R2 is finite: if u_{j−m+1}, …, u_j are stored the context is known; otherwise one runs over the finitely many possible looked-at parts.

## 3. Lemma 5.4′ (Entry 24.3) and the code

**Rule of Entry 24.2** (d ≥ 3; a = v_i − v_{i−1}, a′ = v_{i−1} − v_{i−2}): frame context (i ≥ 2, a′ ⊥ a): ranks S = a ↦ 3, O ↦ 2, B = −a′ ↦ 1, F = a′ ↦ 0; no-frame context (i = 1 or a′ = a): S ↦ 1, P ↦ 0. This is a B_d-invariant rank rule with look-back 2 (the classes are defined by equality, negation and perpendicularity of steps).

**Trimming of `pt_kill3.c`** (inherited from the Pönitz–Tittmann automaton `pt_auto.c`): for a walk v_0 … v_n put q_k(n) = (n − k) + ‖v_n − v_k‖_1 and k^*(n) = min{k < n : q_k(n) ≤ K}; store v_{k^*}, …, v_n.

**Lemma T [proved].** For K ≥ 2 this is a trimming map in the sense of §2.2, B_d-equivariant.
*Proof.* q_{n−1}(n) = 2 ≤ K, so k^* exists and the stored string has at least one step. q_k(n+1) ≥ q_k(n), because the elapsed time grows by 1 and the distance drops by at most 1. Hence k < k^*(n) implies q_k(n+1) > K, so k^*(n+1) = min{k^*(n) ≤ k ≤ n : q_k(n+1) ≤ K}, which is computed from the stored suffix and the new step: τ(s·e) = τ(τ(s)·e). The ℓ¹ norm is B_d-invariant. ∎

**Lemma 5.4′ [proved].** Let K ≥ 2 and H ≤ B_d. The suffix automaton with the trimming above and the rejection "R1, or: for some stored 1 ≤ j ≤ L−1 with u ∼ u_j,
- j ≥ 2: rank_{(u_{j−2},u_{j−1},u_j)}(u_{j+1}) < rank(u);
- j = 1: rank(u_2) < rank(u) in the no-frame context and in the frame context for every a′ ⊥ a = u_1 − u_0",

lumped by H, is a covering automaton for (Z^d, π) for every refinement π of the rule. Hence, by [HC] Cor 5.3, an exact certificate (x > 0, θ < 1, P_d ≥ α_{λ,q}(d) for the degrees that occur, P_{deg s}(M′x)_s ≤ θ x_s) on this automaton proves SSM on Z^d for all activities ≤ λ.

*Proof.* The rejection is R1 or R2 of §2.3 for this rule: for j ≥ 2 the context of every history ending with the stored steps is (u_{j−2}, u_{j−1}, u_j); for j = 1 a history ending with the step u_0 → u_1 is either that step alone (no frame), or has a previous step a′ ≠ −a (self-avoidance), which is a (no frame) or perpendicular to a (frame with that a′). So Lemma B gives soundness for T^ρ and invariance; Lemma T gives the trimming map; Lemma 0 gives T^+_π ⊆ T^ρ; Lemma A concludes. ∎

**Check of `src/pt_kill3.c` against the lemma [checked by reading; lines of the file at commit 22043d76].**
- l. 78–82 `rnk(ap, a, d)`: frame iff `ap ≥ 0` and `ap/2 ≠ a/2` (different axis); classes S, F (= ap), B (= ap^1), O; no-frame: S, P. Matches the rule.
- l. 121–125: R1 (new vertex equals a stored vertex u_0 … u_{L−1}; it cannot equal u_L).
- l. 126–139: loop over stored j = 1 … L−1; `nd == 1` and `ok` select u ∼ u_j and `cd` is the direction from u_j to u; a = s[j−1], b = s[j] (exit). j ≥ 2: `rnk(s[j−2],a,b) < rnk(s[j−2],a,cd)`. j = 1: the same inequality for `ap = −1` and for all `ap ≠ a^1` (which includes ap = a, again no-frame, and all perpendicular ap). Matches the lemma.
- l. 140–185: trimming as in Lemma T (`while (n−st) + dist(oldest) > K` drop the oldest; BRIDGE and POLICY are off in these runs).
- l. 85–93 `canon_zd`: axes renamed in order of first use, first use positive. This is a complete invariant of the B_d-orbit of a step string (the renaming is a signed permutation, and two strings in one orbit get the same image), so states are B_d-orbits.
- l. 286–311: steps on used axes are tried one by one; the 2(D−used) directions on unused axes are represented by one of them with that multiplicity. By Remark (3) of §2.2 they are all accepted or all rejected and lead to the same state.
- l. 229–237 (validator `brec`): strict kills with the true context of the full walk, 1 ≤ j ≤ n−1. Matches T^ρ.

One thing the lemma does not cover and the lead should keep in mind: the certificate also needs P_d ≥ α_{λ,q}(d) for every degree d ≤ 5 that occurs and for the root's 6 (only finiteness there); that is the analytic side ([HC] §3, `src/ssm/`), not checked here.

## 4. What the Entry 24 rule prunes (d = 3 against d ≥ 4)

A square v_i, v_i + b, v_i + b + c, v_i + c (b ⊥ c) is traversed in two orientations from v_i; the orientation leaving along b is killed iff ρ(b) < ρ(c) at v_i. So exactly one orientation is killed unless b and c are tied. **[proved]** With the Entry 24 rule the squares that escape in both orientations are:
- at the root (i = 0, no order);
- in the no-frame context, squares spanned by two directions of P: all d ≥ 3;
- in the frame context, squares spanned by two directions of O: these exist only for d ≥ 4 (for d = 3, O = {±e} contains no perpendicular pair). So the statement of Entry 24.2 "only squares spanned by two directions of P escape" is correct for d = 3 and needs "and of O" for d ≥ 4.

Longer cycles through v_i escape when the exit and the return direction are tied; in d = 3, frame context, that is exit +e and return from −e (or the reverse), at least a hexagon.

## 5. The recency-frame rule

**Definition.** At v_i (i ≥ 1) with history s_1 … s_i, a = s_i, list the axes in order of most recent use: d_1 = a; d_2 = the most recent step on an axis other than that of d_1; d_3 = the most recent step on a third axis; and so on, d_1, …, d_r (r = number of axes used). The classes of the non-back directions are
- S = {d_1}; F_k = {d_k} and B_k = {−d_k} for 2 ≤ k ≤ r; U = the directions on the d − r unused axes (written P if r = 1 and O if r ≥ 2);
- a context flag: *turn* (i ≥ 2 and s_{i−1} not parallel to a, so d_2 = s_{i−1}) or *straight* (i = 1 or s_{i−1} = a). (s_{i−1} = −a cannot occur on a self-avoiding walk, so the two cases are exhaustive; wording point of referee 13.)

A rank string gives a rank to every class in each of the two contexts. For d = 3 that is S, F_2, B_2, F_3, B_3, O in the turn context and S, F_2, B_2, F_3, B_3, O, P in the straight context (13 integers). The Entry 24 rule is the special case turn: (3, 0, 1, 2, 2, 2), straight: all non-S classes tied.

**Proposition 2 [proved].** (a) The recency-frame rule is a B_d-invariant rank rule with full look-back. (b) If in each context the ranks of the classes that can occur together are pairwise distinct (O needs r ≥ 2 and P needs r = 1, so O and P may share a rank), its ties are exactly the forced ties of Prop. 1(d): two directions are tied iff both lie on axes the walk has not used before v_i. No B_d-invariant rule has fewer ties. (c) In d = 3 with pairwise distinct ranks, the squares through v_i that escape in both orientations are those at the root and those at vertices of the initial straight segment of the walk (r = 1) spanned by two directions of P.

*Proof.* (a) The list d_1, …, d_r is defined by equality of axes and order of occurrence, so g maps the list of s to the list of g·s, the classes to the classes, and the flag to the flag. (b) The classes S, F_k, B_k are singletons and U is the orbit of Prop. 1(d). (c) b ⊥ c are tied only if both are in U, which needs two unused axes, i.e. r = 1 when d = 3; r = 1 means all steps so far are parallel. ∎

**Automaton.** Use the trimming of Lemma T and the rejection "R1 or R2" of §2.3. For this rule R2 at stored index j reads: let the stored steps before u_j be t_1 … t_j. Every history ending with them has a recency list that starts with the list of t_1 … t_j (stored steps are the most recent ones) and continues with an *extension*: a sequence of distinct axes not seen in the stored steps, each with a sign, of any length from 0 to the number of unseen axes. The flag is given by t_{j−1} if j ≥ 2. (The exit u_j → u_{j+1} is the step t_{j+1}; it is compared, not part of the context.) For j = 1 the contexts are the pairs (straight, any extension, including the empty one: the previous step is absent or equal to a) and (turn, any nonempty extension: the previous step is its first entry). R2 holds iff the strict inequality holds for all these finitely many (list, flag) pairs. (Every such pair is realised by a self-avoiding history: prefix the stored steps by one leg per extension axis, oldest first, and by one more step a in the straight case; so the test is exact relative to histories that end at u_j, not only sufficient; a context may still be incompatible with the later stored vertices u_{j+1}, …, u_L (referee 13: e.g. steps +e1, +e2, −e1, −e1, −e2 return to u_0 − t_1), which only makes R2 weaker, never unsound. Soundness needs only that no true context is missing.)

**Corollary C [proved].** For every rank string, K ≥ 2 and H ≤ B_d, the suffix automaton just described is a covering automaton for (Z^d, π), π any refinement of the recency-frame rule; [HC] Cor 5.3 applies to it.
*Proof.* Lemma 0, Lemma B (the contexts listed are exactly those of the histories ending with the stored steps, by the description of the recency list), Lemma T and Lemma A. ∎

Unlike the two-step rule, the automaton's walk counts a_n need not equal the free-walk counts c_n even for small n: a kill whose context lies before the stored suffix (or before the start, which the automaton cannot distinguish from "not stored") is dropped unless it is certain. Only a_n ≥ c_n holds. The test in the code is therefore a soundness test, not an equality.

## 6. Measurements

See `results/z3-recency-rule-2026-12-07.md` for the commands, the search, the table and the status of each number.

## 7. Checks of this note (2026-12-07)

A helper agent that did not write the note read it as a referee and wrote its own program from §§2.3, 3, 5 before seeing `pt_kill3r.c` (it never opened it).
- Referee read: no gap found in Prop. 1, Lemma 0, Lemma A, Lemma B, Lemma T, Lemma 5.4′, Prop. 2, Cor. C, nor in applying [HC] Thm 4.1 / Cor 5.3 to a non-invariant refinement. One overstatement (the forced tie needs the lumping group to contain B_d^+) and eight wording points; all are fixed above. It also noted that Lemma A never uses that 𝒯(v) is closed under prefixes.
- The code check of `pt_kill3.c` in §3 was **not** repeated by the helper; it is one reading, by the author of this note.
- Its program (`src/indep/recency_check.py`, pure Python) agrees with `pt_kill3r.c` on states, transitions, degree counts, walk counts a_n and growth for both rules at K = 10, 12, 14, 16, and its soundness assertions pass; details in the results file.
- One reader, same model family as the author: this is a first referee pass, not the lab's fresh-referee step.

**Fresh referee (referee 12, `notes/referee12-recency-2026-12-07.md`), same day, after J's answer to Q5.** Scope: the recency rule only, with the rank string used for the K = 18 certificate, **rule B**: turn S 9, F_2 7, B_2 1, F_3 3, B_3 5, O 4; straight S 9, F_2 5, B_2 7, F_3 1, B_3 3, O 0, P 0 (`KILLR="9 7 1 3 5 4 9 5 7 1 3 0 0"`). Verdict HOLDS: no gap in Lemma 0, A, B, T, Prop. 2, Cor. C or in the use of [HC] Thm 4.1 / Cor 5.3; six wording points, taken in above (this paragraph answers the sixth). It did not review Lemma 5.4′, the `pt_kill3.c` reading of §3, or §4. It found a real defect in `src/pt_kill3r.c` (the rank of P was read out of bounds; the value read was 0, which is the specified rank, so no automaton changed); fixed, see JOURNAL Entry 27.
