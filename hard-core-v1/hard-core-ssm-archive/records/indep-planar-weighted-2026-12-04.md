# Independent check: degree-weighted SSM certificates on honeycomb and triangular lattices (2026-12-04)

Independent checker (Claude subagent). I did **not** open `src/pt_lattice_w.c`, `src/w_check.c` or `results/planar-weighted-ssm-2026-12-04.md`. The automaton is the independent one from `src/indep/planar_free.c` (built from the spec, see results/indep-planar-kill-2026-12-04.md). The α-bounds and the weighted check are new code.

- **Code (new, in `src/indep/`):**
  - `planar_w.c`: a copy of `planar_free.c` with two added modes, `wcert` (exact weighted Collatz–Wielandt check) and `lam` (float λ*(q) scan + golden refinement). The automaton build is unchanged. sha256 1c281b96…95cc.
  - `psi_j_iv.py`: rigorous interval branch and bound for the per-node factor, any rational λ, q (generalises `psi_bb_iv.py`). sha256 d38e3f0e…a6.
- **Build / run:**
  ```
  gcc -O2 -fopenmp src/indep/planar_w.c -o pw -lm
  OMP_NUM_THREADS=2 ./pw wcert LAT K LAMNUM LAMDEN QNUM QDEN P_1 ... P_{D-1}
  OMP_NUM_THREADS=4 ./pw lam LAT K QLO QHI QSTEP LAMGUESS GOLDTOL
  python3 src/indep/psi_j_iv.py MODE LAMNUM LAMDEN QNUM QDEN P
  ```
- **Machine:** cloud VM, Intel Xeon @ 2.30 GHz, 4 cores, 15 GB RAM, gcc 13.3, Python 3 + mpmath 1.3.0. Peak RSS ≤ 0.6 GB per run. Each run took ≤ 8 min.
- **Repo:** runs were made at HEAD a2b0c13e…f9baceb5. At the time of writing, HEAD b261185d already contains `planar_w.c` and `psi_j_iv.py` identical to the versions run (`git diff` empty). Logs are in the scratchpad and are not in the repo.

## 1. Per-node factors α(d) [verified: mpmath interval branch and bound]

**Function.** Ψ^{(j)}(x,y) = G(λ(1−x)^j(1−y))^{q/2}(j x^p + y^p)^{q−1} on [0,1]², with a = q/(q−1), p = a/2, q/a = q−1. Mode 0 is the 1-D Ψ_1(t) = G(λ(1−t))^{q/2} t^{q/2}, i.e. ξ_q(1).

**Box bound.** On a box, Ψ ≤ A(lower corner)·B(upper corner), since the G-part is nonincreasing and the sum-part nondecreasing in every coordinate. The bound uses mpmath `iv` at 60 bits, with exact dyadic corners. A box is accepted when the interval's upper end is ≤ T = P/2^40.

**Assembly of P_d.**
- P_1 bounds sup Ψ_1.
- For d ≥ 2, P_d ≥ max(P_{d−1}, sup Ψ^{(d−1)}).
- By Lemma 2.1′ (notes/free-tree-proof.md), α(d) ≤ max_{j≤d−1} sup Ψ^{(j)}. Ψ^{(j)} with y = 0 or y = x gives the patterns with zeros and the all-equal patterns, which also covers ξ(k) for k ≤ d. So P_d/2^40 ≥ α(d), and P_d is nondecreasing in d.
- The automaton out-degree is ≥ the true child count, so monotonicity is what is needed.

**Scope of the reduction lemma.**
- *Honeycomb (d ≤ 2):* the lemma is **not needed**. Ψ^{(1)}(x,y) = Ψ_2(x,y) exactly, so the 2-D run is a full-square bound on α(2).
- *Triangular (d ≤ 5):* Lemma 2.1′ is stated for d ≤ 3. Its proof (two values at most; at most one entry at the smaller value) does not use d ≤ 3 until the final enumeration. For d = 4, 5 it gives the families j ≤ d−1 [sketch: extension of the stated proof, not separately written up].

**Root.** The root (hc deg 3, tri deg 6) is never re-entered (checked). It gets the trivial P_D = D·2^40. This is valid because G ≤ 1 and Σt^p ≤ D, so Ψ_D ≤ D^{q−1} ≤ D.

**Targets and observed maxima.** Targets were set to (float sup)·(1+3e−5), except the tighter P_1 values (2e−6). In every 2-D run the best point is the equal pattern (x = y) or (x, 0), i.e. a ξ(k) value, which agrees with Lemma 2.1′ / SSŠY.

| λ, q | mode | target P | T = P/2^40 | float sup (best point) | boxes | time |
|---|---|---|---|---|---|---|
| **hc 51/10, 147/100** | 0 (α1) | 584808892085 | 0.531880588901 | 0.531879525 | 3.3e3 | <1 s |
| | 1 (α2, full square) | 598977363886 | 0.544766738936 | 0.544750396 (0.5206, 0.5206) | 7.3e5 | 86 s |
| **tri 143/100, 17/10** | 0 | 301690303479 | 0.274385732590 | 0.274385184 | 4.9e3 | <1 s |
| | 1 | 328560926461 | 0.298824421826 | 0.298815457 (0.4243, 0.4243) | 1.0e6 | 121 s |
| | 2 | 333046629323 | 0.302904144813 | 0.302895058 (0.3245, 0.3245) | 1.5e6 | 184 s |
| | 3 | 333037304297 (< P_3) | 0.302895663751 | 0.302894979 (0.3245, 0) | 5.5e4 | 6 s |
| | 4 | 333046629323 | 0.302904144813 | 0.301858410 | 6.8e3 | 1 s |
| hc 103/20, 71/50 | 0 and 1 | 599194410025 | 0.544964141250 | 0.544947793 (ξ(1) > ξ(2)) | 2.0e5 | 22 s |
| hc 1031/200, 14201/10000 | 0 and 1 | 599335260039 | 0.545092243591 | 0.545075891 | 6.6e5 | 73 s |
| tri 36/25, 43/25 | 0 / 1 / 2 / 3 / 4 | 298286737134 / 327906463597 / 334057090227 / 334116236879 / 334116236879 | | ξ(1..4); α(5) = ξ(4) | ≤ 2.0e6 | ≤ 259 s |
| tri 1443/1000, 4297/2500 | 0 / 1 / 2 / 3 / 4 | 298900297709 / 328422179022 / 334492871036 / 334492871036 / 334492871036 | | ξ(3) max; α(4) = α(5) = ξ(3) | ≤ 1.6e6 | ≤ 189 s |

All runs PASS. Resulting P vectors (non-root):

| case | P_1 | P_2 | P_3 | P_4 | P_5 |
|---|---|---|---|---|---|
| hc 51/10, 147/100 | 584808892085 | 598977363886 | | | |
| tri 143/100, 17/10 | 301690303479 | 328560926461 | 333046629323 | 333046629323 | 333046629323 |
| hc 103/20, 71/50 | 599194410025 | 599194410025 | | | |
| hc 1031/200, 14201/10000 | 599335260039 | 599335260039 | | | |
| tri 36/25, 43/25 | 298286737134 | 327906463597 | 334057090227 | 334116236879 | 334116236879 |
| tri 1443/1000, 4297/2500 | 298900297709 | 328422179022 | 334492871036 | 334492871036 | 334492871036 |

## 2. Exact weighted certificate [verified: exact unsigned 128-bit integer check on every state; automaton = planar_free.c construction]

**Method.**
1. Power iteration (shifted) on diag(P_deg/2^40)·M gives a float vector v.
2. Set x = ⌊2^40 v/max v⌋ + 1.
3. Raise x_s to ⌈B_s x/ρ′⌉ + 1 where B_s x > ρ′x_s, with ρ′ = ρ(1+1e−9). Repeat until no exact failure remains.
4. Final pass, with Mx recomputed from scratch: P_{deg(s)}·(Mx)_s·2^20 ≤ (2^20−1)·2^40·x_s for every state s. deg(s) is the CSR row length, i.e. out-transitions with multiplicity.
5. Overflow: x_max < 2^41 and P < 2^43, so every product is < 2^127.

**Built-in checks.** Each run checks that no edge enters the root and that every non-root state has deg ≤ D−1. Both hold: hc deg histogram 0/1/2/3 = 410784 / 2757420 / 5869389 / 1; tri 0..6 = 691650 / 1299474 / 2024742 / 2568414 / 1551174 / 934758 / 1. State counts equal the earlier independent build: hc K=30 9,037,594 states / 14,496,201 edges; tri K=16 9,070,213 / 23,932,692.

| lattice, R, K | λ | q | float ρ(diag(P/2^40)M) | exact max ratio | result | time |
|---|---|---|---|---|---|---|
| **honeycomb 01, 30** | **51/10** | **147/100** | 0.997688836779 | **0.997688838** | **PASS** | 48 s |
| **triangular 03421, 16** | **143/100** | **17/10** | 0.995811667023 | **0.995811706** | **PASS** | 44 s |
| honeycomb 01, 30 | 103/20 = 5.15 | 71/50 | 0.999717888676 | 0.999717890 | **PASS** | 38 s |
| honeycomb 01, 30 | 1031/200 = 5.155 | 14201/10000 | 0.999952887996 | 0.999952889 | **PASS** | 37 s |
| triangular 03421, 16 | 36/25 = 1.44 | 43/25 | 0.998379198707 | 0.998380217 | **PASS** | 30 s |
| triangular 03421, 16 | 1443/1000 = 1.443 | 4297/2500 | 0.999608691748 | 0.999608693 | **PASS** | 31 s |
| control: honeycomb 01, 30 | 129/25 = 5.16 | 71/50 | 1.000377905 | 1.000377906 | FAIL (7,790,317 states), as expected | 25 s |

The control used P_1 = P_2 = 599590000000, which is above the float α, so the failure is genuine.

**Conclusion [verified, given Lemma 2.1′ for tri d = 4, 5 and the planar_free.c automaton].** ρ(diag(α(deg s))·M) ≤ 1 − 2^−20 < 1 holds for the two stated parameter sets. It also holds for honeycomb λ = 5.155 (q = 1.4201) and triangular λ = 1.443 (q = 1.7188).

**Comparison with the claims.**
- My max ratios are **lower** than the claimed ones: 0.99769 vs ≈ 0.9981 for honeycomb, 0.99581 vs ≈ 0.9963 for triangular. The gap of about 4–5e−4 is larger than the 2–5e−7 discretisation effect seen on Z².
- **Likely cause [heuristic]:** the other program uses looser α bounds (larger P_d, about 4e−4 above sup), or a different degree convention. Every claimed ratio is still an upper bound on mine, so there is no disagreement about PASS. The lead may want to compare P_d vectors.

**Bug caught during the run.** In the first copy, `wcert` inherited planar_free.c's "argv[4] = rank string" override. As a result, the first honeycomb run used R = "51", i.e. effectively the mirror ordering R = 10. It gave the same states and the same ratio, consistent with the mirror symmetry found earlier. The override now applies only to the `brute` / `autom` modes, and all reported runs print R=01 / R=03421.

## 3. Float λ*(q) [heuristic: float power iteration to 1e−11 + secant; α(d) = max_{k≤d} ξ_q(k), confirmed to be the true α at the certified points by the B&B best points]

**Honeycomb K = 30.**
- Grid: q = 1.418 / 1.421 / 1.424 gives λ* = 5.14023 / 5.15596 / 5.15469.
- Golden refinement (tolerance 2e−4) gives **q ≈ 1.4201, λ* ≈ 5.15632**.
- The optimum sits at the kink ξ_q(1) = ξ_q(2). Run time 178 s.

**Triangular K = 16.**
- Scan q ∈ [1.65, 1.85], step 0.02, gives λ*:

| q | 1.65 | 1.67 | 1.69 | 1.71 | 1.73 | 1.75 | 1.77 | 1.79 | 1.81 | 1.83 | 1.85 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| λ* | 1.43006 | 1.43424 | 1.43831 | 1.44230 | 1.44358 | 1.44277 | 1.44167 | 1.43883 | 1.43603 | 1.43325 | 1.43049 |

- Golden refinement gives **q ≈ 1.7188, λ* ≈ 1.44403**, at the kink ξ_q(3) = ξ_q(4). Run time 400 s.
- This is consistent with the other implementation's ≈ 1.440 at q = 1.7 (mine is 1.4383 at q = 1.69 and 1.4423 at q = 1.71).

**Certified margins.** The certified 5.155 and 1.443 are within 0.03% and 0.07% of these float optima.

## Scope and caveats
- **Not checked here:** the implication "ρ < 1 ⇒ SSM" (Theorem 2 / its lattice versions), and soundness of the kill automaton beyond the walk counts matched earlier (hc n ≤ 29, tri n ≤ 14).
- **Shared code:** the automaton is shared with planar_free.c, so a build error would affect both of its checks. The α bounds, the weighting, the vector x and the exact check are new.
- **Triangular d = 4, 5:** these rely on the d ≤ 5 extension of Lemma 2.1′'s reduction, which is a sketch. A full 3-D check of Ψ_3, as done for Z², was not run; it is too costly in mpmath at this slack. A 4-D or 5-D check was not attempted.
