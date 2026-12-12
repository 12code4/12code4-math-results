# Independent re-check (second implementation): polyhex growth bound lambda <= 5.6859 (R=2 DFS window grammar)

Independent second implementation, written from the mathematical description only
(the first program in `../src/` and the results in `../results/` were not read).
Machine: 4-core cloud VM, Python 3, 2026-12-04.

## Files
- `hexgram.py`: window/frame bitmask machinery, closure (reachable types + productive exits), polynomial expansion
- `analyze.py`: critical point (dense Newton + bisection), exact rational certificate, series to x^12 -> `log_R2.txt`, `cert_R2.json`
- `layered.py`: second, scalable evaluator (layered DAG, Newton-GMRES, power iteration) -> `log_layered_R2.txt`
- `brute.py`: Redelmeier counts; real DFS vs grammar in lock-step for every (P, root), |P| <= 8 -> `log_brute_R2.txt`
- `derivcount.py`: direct recursive count of grammar derivations (no polynomial compilation) -> `log_derivcount_R2.txt`

## Results (R=2)
- (a) 27 entry types (normalised by rotation so the incoming direction is 0), 66 variables (type, exit),
  603 monomials, max 3 children per non-root node (two neighbours shared with the parent are always tested).
  Critical value **1/x_c = 5.6858725** [verified, numerical: dense Newton bisection 5.685872521; Newton-GMRES
  bisection 5.685872501; extrapolation of (1-rho)^2 gives 5.68587256]. Agrees with the claimed 5.6858725.
- (b) Own certificate: y = LFP at x1 = midpoint(1/5.6859, x_c), scaled by (1+1e-12) and rounded to rationals.
  Exact `Fraction` check: x0*F(y) <= y for all 66 variables, all y_i > 0, max ratio 0.999997584 (slack 2.4e-6).
  **[verified, exact rational arithmetic]** => lambda <= 5.6859.
- (c) Redelmeier counts n=1..11 match A001207. For all 165,106 (P,root) pairs with n <= 8 (sum n*A(n)), the real DFS
  tree is a derivation of my grammar: grammar state is a subset of the real tested set at every step, real U is
  within the allowed set, order consistent, every (type, exit) pair is in the closure, trees decode to P and are
  pairwise distinct (count = n*A(n)). 0 failures [verified n <= 8]. Grammar coefficients
  1, 6, 33, 176, 930, 4884, 25582, 133967, 702397, 3690169, 19434535, 102623437 (n=1..12) dominate n*A(n),
  exactly equal for n <= 6; identical from two independent counting routes.
- (e) R=3 not attempted here (closure alone: 33,467 types, 318,211 variables, 114 s).

## (d) Rigour assessment
- Encoding injective [proved]: a cell of P is tested at the first visited neighbour; if untested there it becomes
  that node's child; if already tested, the tester listed it and it is in P, so it was made a child. Connectivity
  gives visited set = P; direction labels reconstruct positions, so (P,r) -> tree is injective.
- State subset invariant [proved by induction]: entry S ⊆ tested; S ∪ N(v) ⊆ tested after v's tests; exits returned
  are subsets of tested; restriction/forgetting only removes cells. Allowed set N(v)\S ⊇ real U, fixed order is
  consistent on subsets, and allowed set depends only on the entry state (as in the real DFS, U is fixed before children).
- Supersolution lemma [proved]: F has nonnegative integer coefficients and every equation carries a factor x, so the
  formal solution is the Kleene limit; truncations are bounded by Kleene iterates <= y; hence all Y(x0) converge,
  the root series x0*G(Y(x0)) is finite, limsup (n A(n))^{1/n} <= 1/x0. Root equation needs no check.
- Determinism: each tree has exactly one exit sequence, so there is no double counting (it would be harmless anyway).
- Only implementation risk: an incomplete closure (missing exit) would drop derivations; my closure iterates to a
  fixed point and the brute force covers n <= 8. **No flaw found.** Margin is thin (relative 4.8e-6 above x_c's
  growth value), but the exact check makes it rigorous.
