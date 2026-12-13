# check2: independent second-program check of the edge-chain certificates

Written by a helper agent (2026-12-08, 05:07–06:30 UTC) from the mathematical description only; it did not open `../src/`. It saw the first program's logs in `../results/` but none of its code uses them. The report text was returned to the lead, who saved it here unchanged in substance.

## Results
"Bound" = rigorous upper bound on max_s (T h − h).

| file | k | a (p = a/2^16) | SHA256 | bound (int/2^38) | exact max | verdict | runtime (bounds / exact) |
|---|---|---|---|---|---|---|---|
| cert_k18_a45695.npz | 18 | 45695 (0.69725037) | eb99c590b79a881f2187584b01e5f953ec2883f68c3951ef7871ab4497a5413d | −117576582/2^38 = −4.2774111e−4 | −4.27741126e−4 (state 65633) | PASS | 0.1 s / 2.4 s |
| cert_k20_a45740.npz | 20 | 45740 (0.69793701) | b8fe25b5e6b2c052ec6f41a6ef638ff87b78841dffba0ef74924e0c4816e74c6 | −184823970/2^38 = −6.7238569e−4 | −6.72385703e−4 (states 41473, 57857) | PASS | 0.5 s / 11.9 s |
| cert_k22_a45781.npz | 22 | 45781 (0.69856262) | a5ab39c83804b13ac1ce2992761c5f6329b374b1d240c45a154227527700c93e | −122373656/2^38 = −4.4519277e−4 | −4.45192780e−4 (5 tied states, first 655392) | PASS | 3.3 s / 56.6 s |

Each exact maximum lies inside the [lower, upper] bracket (about 10 ulps of 2^−38). The first program's logged bounds (−695·2^−20 for k=20, −456·2^−20 for k=22) lie above the exact values, as they must. Machine: 4-core VM, Python 3.13.18, numpy 2.5.3, one core. Full records with SHA256s: `results.jsonl`. To re-run on all certificates: `python3 run_all.py`.

## 1. Method
- Given J = j, the bits c_{j+1..j+k−1} are independent of {J = j}; each is identically 0 or Bernoulli(p). So E[h(s′) | J = j] = G(M_j), G(M) = Σ_{t⊆M} p^|t|(1−p)^{|M|−|t|} h(t). All 2^{k−1} values of G come from k−1 passes F(x∪i) ← (1−p)F(x) + pF(x∪i).
- Backward recursion: R_j := E[−2(J−j) + h(s′) | J ≥ j] satisfies R_j = q_j G(M_j) + (1−q_j)(R_{j+1} − 2). Exact geometric tail: for j ≥ k, q_j = p and M_j is full, so R_j = R* = G(full) − 2(1−p)/p. Run from R_k = R* down to j = 0; then E_s[Δr + h(s′)] = 1 + R_0.
- Bits: W = 1 | (s≪1) | (ones at bits ≥ k); Dv = W | (W≪1); bit j of Dv = [q_j > 0]; M_j = (Dv ≫ (j+1)) & (2^{k−1} − 1).
- Rigorous evaluation (`fastcheck.py`): int64 multiples of 2^−38; H·2^18 is exact.
- Exact evaluation (`exactref.exact_closed_form`, `run_exact.py`): closed form E[J] = Σ_{m=1}^{k−1}(1−p)^{n_m} + (1−p)^{n_k}/p; E[h(s′)] = Σ_{j≤k−2, q_j>0} p(1−p)^{n_j}G(M_j) + (1−p)^{n_{k−1}}G(full); everything over one denominator a·2^{16(2k−1)+scale_bits} (≈600-bit integers). Returns the exact max and argmax set.

## 2. Why every rounding is safe
- Every update ⌈(b·X + a·Y)/2^16⌉, b = 2^16 − a, has nonnegative weights, so upper bounds in give an upper bound out; the ceiling is exact integer arithmetic.
- The "−2" steps and the final D = 2^S + R_0 − H·2^18 are exact.
- In R*, the positive constant 2b·2^S/a is rounded down, so R* is rounded up.
- By induction B_up(s) ≥ D(s) for all s; PASS means max B_up < 0 as an integer comparison. A mirror run with floor gives B_lo ≤ D.
- Overflow asserted before every multiplication (|operands| < 2^46). The infinite tail is exact (closed form for R*), no truncation.

## 3. Validation
- (a) Brute force, k = 1..5: random rational h and p; all 2^{2k} open-bit vectors, plus the leftover event {c_0..c_k = 0} added exactly. 184/184 cases agree exactly.
- (b) Rounding brackets, k = 1..10, random int32 H and a, S = 38 and S = 24: lo ≤ exact ≤ up in 6138/6138 cases.
- (c) Third formula on the real k=18 certificate (direct subset sum, no transform/recursion) for the argmax state, states 0 and 131071, and 3 random states: all agree and lie in the bracket.
- (d) Monte Carlo (`mc.log`): coupling of true process and chain on the same site variables, k ∈ {3,6,10}, p ∈ {0.697, 0.7, 0.8}, 20 runs × 300 steps: 0 violations of r_chain ≥ r_true or of the window-superset property. One-step sampling vs exact values: max |z| = 0.88, 1.63, 1.96.
- (e) Not vacuous: the k=18 h at a = 45698 gives +5.8e−4 (FAIL); H reversed gives +9.39 (FAIL).

## 4. Adversarial review
- Domination holds: one chain step is the true one-step map applied to C_t = window ∪ {r − 2i : i ≥ k}, then enlarging below r′ − 2k. Site y_j = r + 1 − 2j has neighbours b_{j−1}, b_j; for j ≥ k both are in C_t, so q_j = p. No site above r + 1 can be occupied, so r′ = r + 1 − 2J. Attractiveness and induction give C_t ⊇ ξ_t, hence r_chain ≥ r_true (simulation agrees).
- Drift to p_c [sketch, standard]: with ε = −max D, r_t + h(s_t) + εt is a supermartingale with bounded second moments of increments, so limsup r_t/t ≤ −ε; the all-ones start is the half-line process, so α(p) < 0; by reflection every finite start dies, θ(p) = 0, so p_c ≥ a/2^16 (non-strict).
- Pitfall caught: the tail must start at J ≥ k (q_{k−1} can be 0 even though s′ ~ μ_p for J ≥ k−1). The helper's first draft got this wrong; brute force caught it at k = 3.
- Minor: state bit order matters (bit i−1 ↔ b_i); all 2^{k−1} states checked, reachable or not; parity consistent; the p* values in `thresh_16_20.log` are float estimates, not certified.
- No error found in the domination claim or in the certificates.
