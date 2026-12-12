Independent audit, 2026-12-08.  Files:
  lam.c        certified Perron root of T_k (sweep matvec, colour-symmetry reduction, a-priori
               rounding bound for nonnegative sums, Collatz-Wielandt).  gcc -O3 -march=native -fopenmp
  validate.py  tr(T_k^N) (exact ints, dense T_k from the definition) == brute-force count of
               proper colourings of P_k x C_N, 21 cases; dense eigvalsh vs C enclosures, 9 cases. ALL OK.
  run_all.sh   the runs (2 threads, sequential); results.txt raw enclosures (exact doubles, %.17g)
  analyse.py   outward rounding to 12 decimals -> analysis.txt
  compare.py   comparison with the other program's hex CW bounds -> compare.txt
  logs/        per-run stderr (iteration history)

Rounding model: every output of T v is a sum of nonnegative doubles reached through at most
n = (k-1)(q-3)+(q-2) sequential additions, so computed c = X(1+theta), |theta| <= (1+u)^n - 1;
ratio r = fl(c/w); reported lo = r_min(1-f), hi = r_max(1+f), f = 2(n+2)u, then one ulp outward.
The iterate w is defined on first-appearance canonical forms, so it is exactly S_q-invariant and
CW over canonical classes equals CW over all of S_k.

Lemma (odd k):  W^p >= lambda_{k+p}/lambda_k.
 * 1^T A_N^m 1 = #colourings of C_N x P_{m+1} = tr(T_{m+1}^N): correct.
 * u = A_N^r 1, k = 2r+1: u^T u = 1^T A_N^{k-1} 1 -- this is the ONLY place oddness is used.
 * u^T A_N^p u <= ||A_N||^p ||u||^2 = rho(A_N)^p ||u||^2 for symmetric A_N, any p >= 1 (odd p ok).
 * tr(T_k^N)^{1/N} -> lambda_k: lambda_k^N <= tr(T_k^N) <= |S_k| lambda_k^N for even N; take N even
   (or note T_k is primitive: irreducible and has triangles a, a+1, a+2 mod q).
 * Only limsup rho(A_N)^{1/N} <= W is needed, and it is elementary: A_N is the principal submatrix
   of T_N on cycle colourings, so rho(A_N) <= lambda_N, and lambda_N^{1/N} -> inf_N lambda_N^{1/N} = W
   (log lambda_N subadditive; Z(m x n) submultiplicative in each side).  The paper's
   "rho(A_N)^{1/N} -> W" is true but more than needed; citing or proving only this direction
   makes the proof self-contained.
 * Positivity of the denominator: q >= 3, P_k x C_N has proper colourings.
 Verdict: complete, modulo stating the limit facts above.

Even k: the argument does not apply (1^T A^{k-1} 1 = u^T A u is not a squared norm).  Trivial
failure at k = 0 (lambda_0 = 1): the claim would say W^p >= lambda_p, but lambda_p >= W^p always,
and lambda_1 = q-1 > W.  For k >= 1 no failure found: q=3 (W = (4/3)^{3/2}) consecutive ratios
lambda_{m+1}/lambda_m increase monotonically for m = 1..21 and all stay below W
(lambda_1 = 2, lambda_2 = 3 exactly), so lambda_{k+p}/lambda_k < W^p for all even k >= 2, k+p <= 22.
For q = 4,5,6 the ratios also increase monotonically through both parities (no rigorous W upper
bound used, so this is only consistent with, not a test of, the even-k statement).
