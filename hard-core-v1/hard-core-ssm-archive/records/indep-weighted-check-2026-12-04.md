# Independent check of the degree-weighted SSM certificates (2026-12-04)

Second-program recheck of the weighted criterion in JOURNAL Entry 3, sections 3.4 and 3.6. The criterion is ρ(diag(α(deg s))·M) < 1. Parameters: q = 8059/5000, a = q/(q−1) = 8059/3059, p = a/2 = 8059/6118.

**Files not opened:** `src/ssm/xi_bounds.py`, `src/ssm/sym_check.py`, `src/pt_kill.c`, `src/pt_kill_w.c`, `src/pt_cour.c`.
**Code reused:** the automaton construction in `src/indep/autom.c`, which an earlier independent checker wrote from the spec. Its build loop is copied unchanged.

- **Machine:** cloud VM, Intel Xeon @ 2.10 GHz, 4 cores (≤ 3 used), 15 GB RAM, gcc 13.3, Python 3 with mpmath 1.3.0.
- **Repo HEAD:** b03f6eed. The new files below are uncommitted.

## Code (all new, in `problems/hard-core/src/indep/`)
| file | what it does |
|---|---|
| `xi_exact.py` | Exact rational upper bounds for ξ(1), ξ(2), ξ(3). No floating point is used in the proof. |
| `psi_bb.c` | Rigorous branch and bound directly on Ψ_d over [0,1]^d (d = 1, 2, 3), in double with outward rounding. |
| `psi_bb_iv.py` | The same branch and bound using mpmath interval arithmetic (iv, 60 bits), as a cross-check of `psi_bb.c`. |
| `autom_w.c` | Builds M (copied from autom.c), records out-degrees, power-iterates diag(P_d/2^40)·M, constructs its own integer x and runs the exact 128-bit check. |

Build and run commands:
```
python3 xi_exact.py
gcc -O2 psi_bb.c -o psi_bb -lm;            ./psi_bb d LAMNUM LAMDEN P [minwidth]
python3 psi_bb_iv.py d LAMNUM LAMDEN P
gcc -O2 -fopenmp autom_w.c -o autom_w -lm; OMP_NUM_THREADS=3 ./autom_w K P1 P2 P3 [P4=P3]
```

## 1. Bounds on α(d)

### 1a. Equal entries: ξ(k), exact rational proof
**Method.** Write f(t) = t·F/(1+F) with F = λ(1−t)^k. Then sign (log f)′ = sign g(t), where g(t) = (1−t)(1+λ(1−t)^k) − kt. The function g is strictly decreasing, with g(0) > 0 > g(1), so f is unimodal.

1. Bisection on dyadic t of width 2^−80 brackets the root t* exactly: g(t_l) > 0 > g(t_h).
2. On that bracket, sup f ≤ U = t_h·G(λ(1−t_l)^k).
3. The statement ξ(k) ≤ P/2^40 then follows from the integer inequality k^6118·U^8059 ≤ (P/2^40)^10000, which is checked exactly with Python big integers.

The whole run takes 2 s.

**[verified, exact rational arithmetic]** All nine checks PASS.

| λ | P set | k | ξ(k) (upper, float) | P/2^40 | relative slack |
|---|---|---|---|---|---|
| 1269/500 | k=22 | 1 | 0.384856095503 | 0.384856124499 | 7.5e-8 |
| | | 2 | 0.410387276222 | 0.410387319748 | 1.06e-7 |
| | | 3 | 0.410408694877 | 0.410408751286 | 1.37e-7 |
| 509/200 | k=24 | 1 | 0.385310298927 | 0.385310327946 | 7.5e-8 |
| | | 2 | 0.410914010525 | 0.410914054088 | 1.06e-7 |
| | | 3 | 0.410953694472 | 0.410953750928 | 1.37e-7 |
| 51/20 | k=26 | 1 | 0.385634018510 | 0.385634047546 | 7.5e-8 |
| | | 2 | 0.411289506613 | 0.411371808112 | 2.0e-4 |
| | | 3 | 0.411342246826 | 0.411424571777 | 2.0e-4 |

**[heuristic, float]** ξ(4) < ξ(3) at all three λ. For example, at λ = 2.55: ξ(1..5) = 0.38563, 0.41129, 0.41134, 0.40588, 0.39914. So for equal patterns α(4) = ξ(3), which agrees with P_4 = P_3.

### 1b. All of [0,1]^d, no reduction lemma
**Method.** Ψ_d(t) = G(λ∏(1−t_i))^{q/2}·(Σt_i^p)^{q−1}. The G-factor is nonincreasing in each t_i and the sum factor is nondecreasing, so on a box [l,u] we have Ψ_d ≤ A(l)·B(u). The only other fact used is the permutation symmetry of Ψ_d, which lets us keep only boxes that meet t_1 ≥ … ≥ t_d. Since Ψ_d is continuous on the closed cube, the bound covers sup over [0,1)^d.

- **`psi_bb.c`:** every +, −, ×, / and pow result is moved 2 ulps outward. glibc documents at most 1 ulp error for pow on x86-64. Exponents and λ are replaced by double bounds on the unfavourable side, and T = P/2^40 is exact.
- **`psi_bb_iv.py`:** the same bound with mpmath intervals throughout. It produced identical box counts in 2-D.

| λ | d | target P | result | boxes | best point found (rel. gap) | time |
|---|---|---|---|---|---|---|
| 51/20 | 1 | 424009119343 | **PASS** | 2.0e4 | equal, 7.5e-8 | <0.1 s |
| 51/20 | 2 | 452308086358 | **PASS** (C and iv) | 6.6e4 | (0.4641, 0.4641), 2.0e-4 | 0.03 s / 8 s |
| 51/20 | 3 | 452366100622 | **PASS** (C); iv: see below | 1.44e7 | (0.3582, 0.3581, 0.3582), 2.0e-4 | 5 s |
| 1269/500 | 1 | 423153783907 | **PASS** | 2.0e4 | 7.5e-8 | <0.1 s |
| 1269/500 | 2 | 451225629955 (tight) | **PASS** | 1.2e8 | (0.46377, 0.46377), 1.06e-7 | 35 s |
| 1269/500 | 3 | 451258219163 = P_3(1+2e-5) | **PASS** | 4.4e8 | equal, 2.0e-5 | 155 s |
| 509/200 | 1 | 423653185879 | **PASS** | 2.0e4 | 7.5e-8 | <0.1 s |
| 509/200 | 2 | 451804780486 (tight) | **PASS** | 1.2e8 | equal, 1.06e-7 | 35 s |
| 509/200 | 3 | 451857464592 = P_3(1+2e-5) | **PASS** | 4.4e8 | equal, 2.0e-5 | 166 s |

**[verified, rigorous 1-/2-/3-D branch and bound, outward-rounded double; 2-D at λ = 2.55 also with mpmath intervals]**

- **k = 26 (λ = 2.55):** α(1), α(2) and α(3) are at most the claimed P_1, P_2 and P_3 over the full cubes. In every case the best point found is the equal pattern, which agrees with the main session's sym_check finding.
- **k = 22 and 24:** the tight P_3 (slack 1.4e-7) is out of reach of this first-order bound in 3-D. Extrapolated cost is about 70 h. So I certified P_3′ = P_3(1+2e-5) instead and reran the automaton with P_3′ (section 2). Both runs still pass, so the k = 22 and k = 24 certificates also need no reduction lemma.

**3-D interval-arithmetic rerun at λ = 2.55** **[verified, mpmath iv, 60 bits]**: `psi_bb_iv.py 3 51 20 452366100622` PASS. It certified 7,099,512 leaf boxes out of 14,415,933 visited, the same counts as the C run, in 2390 s on 1 core. So the full-cube bound sup Ψ_3 ≤ P_3/2^40 at k = 26 also holds without relying on the libm rounding argument.

## 2. Weighted automaton certificate
**Method.**
1. **Build M.** Copied from autom.c: PT memory, rotation-lumped, kills by u_1..u_{L−1} with rank L<R<S. Stored as CSR.
2. **Degrees.** deg(i) is the CSR row length. The code also checks that deg ≤ 3 except at the root, which has deg 4, and that no edge enters the root. Both checks hold for every k.
3. **Power iteration.** Iterate on (B+½I), B = diag(P_deg/2^40)·M, using 3 OpenMP threads. Stop when the Collatz–Wielandt bracket over states with v > 1e-60·max is narrower than 1e-11.
4. **Integer vector.** Set x = ⌊2^40·v/max v⌋ + 1. Then raise x_i to ⌈B_i x/ρ′⌉ + 1 on violating states, with ρ′ = ρ(1+1e-9), until the exact check passes.
5. **Exact check.** P_deg(i)·(Mx)_i·2^20 ≤ (2^20−1)·2^40·x_i on every state, in unsigned 128-bit arithmetic. Here x_max < 2^41, so nothing overflows. The final pass recomputes Mx from scratch.

**Sanity checks.** Free-walk counts e_0ᵀM^n1 for n ≤ 16 equal the brute-force sequence (…, 2178032, 5325240) at k = 22, 24 and 26. At k = 16 the state count 35955 matches the earlier report.

| run | states (claimed) | edges | deg 0 / 1 / 2 / 3 / 4 | float ρ | max ratio (claimed) | result | wall time | peak RSS |
|---|---|---|---|---|---|---|---|---|
| k=22, λ=1269/500 | 3,785,813 (3,785,813) | 7,645,081 | 229,215 / 778,227 / 1,468,260 / 1,310,110 / 1 | 0.9997385193 | 0.999738520 (0.9997387) | **PASS** | 5.5 s | <0.5 GB |
| control k=22, λ=2.545 (k=24 P's) | same | same | same | 1.0010501 | 1.001050129 (≈1.00105) | **FAIL** (3,260,927 states), as expected | 5.0 s | <0.5 GB |
| k=24, λ=509/200 | 18,679,049 (18,679,049) | 37,648,778 | 1,128,263 / 3,873,404 / 7,256,773 / 6,420,608 / 1 | 0.9997334309 | 0.999733432 (0.9997339) | **PASS** | 31 s | 0.74 GB |
| k=26, λ=51/20 | 93,605,397 (93,605,397) | 188,496,309 | 5,610,535 / 19,524,368 / 36,439,542 / 32,030,951 / 1 | 0.9997508460 | 0.999750849 (0.9997511) | **PASS** | 200 s (build 106 s) | 4.9 GB |
| k=22 with own P_3′ = 451258219163 | same | | | 0.9997523348 | 0.999752336 | **PASS** | 7 s | |
| k=24 with own P_3′ = 451857464592 | same | | | 0.9997472466 | 0.999747248 | **PASS** | 41 s | |

**[verified, exact 128-bit integer check on every state; automaton = autom.c construction]** The following all hold for the stated P's:

- ρ(diag(P_deg/2^40)·M) ≤ 1 − 2^−20 at k = 22 (λ = 2.538), k = 24 (λ = 2.545) and k = 26 (λ = 2.55).
- The k = 22 and k = 24 results also hold with my own 3-D-certified P_3′.
- Combined with section 1, ρ(diag(α(deg s))·M) < 1 in all three cases, with α taken over the full cubes and no reduction lemma.

The control at λ = 2.545 with k = 22 fails as claimed. My maximum ratios are slightly below the claimed ones (by about 2–5e-7). That is the expected effect of a different discretisation of x, and every claimed ratio is a valid upper bound.

## Scope and caveats
- **Root weight.** For the root (deg 4) I used P_4 = P_3, as claimed. The root has no incoming edges, so its row does not affect ρ; it only has to be finite. **[verified]** No edge enters state 0.
- **No proof checked.** This file checks the computations only: the α bounds and ρ < 1. It does not check the implication "ρ < 1 ⇒ SSM" (Theorem 2 in notes/free-tree-proof.md), and it does not check the soundness of the kill automaton beyond the matching walk counts for n ≤ 16.
- **Shared code.** The automaton construction is shared with autom.c, so an error in the build would affect both independent checks. The weighting, the vector x and the exact check are new code.
- **Rounding in psi_bb.c.** Its rigour rests on glibc's documented error of at most 1 ulp for pow. The mpmath-interval runs give an independent check of the same bound that does not rely on this.

## Disagreements
None. The state counts match exactly. Every check passes or fails exactly as claimed. My ratios sit 2–5e-7 below the claimed ones.
