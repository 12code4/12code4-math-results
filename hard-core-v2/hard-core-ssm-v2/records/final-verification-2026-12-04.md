# Final verification of the paper's three certificates (2026-12-04, evening)

Independent checker (Claude subagent). I did not open `src/pt_lattice_w.c`, `src/w_check.c`, `src/pt_kill_w.c`, `src/ssm/*`, or the main session's result files. I did not copy any P value from the lab's files: every per-node bound below was recomputed from ξ_q(k) and proved with interval / exact arithmetic. The paper's own P values were checked separately, in §1c.

**Verdict.** All three final certificates **PASS** from source, at exactly the paper's parameters, with my own rigorous per-node bounds:
- Z² k = 26, λ = 51/20
- honeycomb K = 30, λ = 1031/200
- triangular K = 16, λ = 1443/1000

All three also pass with the paper's P values, and those P values are themselves proved upper bounds. Every control slightly above the certified λ **FAILS**. Every number in paper/draft.tex (version at HEAD f1301b63) that I could recompute matches. No mismatch remains; three wording items are listed in §3.

- **Machine:** cloud VM, Intel Xeon @ 2.30 GHz, 4 cores (≤ 3 threads per job, at most one large job at a time), 15 GB RAM, gcc 13.3.0, Python 3 + mpmath 1.3.0.
- **Repo:**
  - The runs started at HEAD e5bcb1a2c2a0f4f1dd5eecef5c98fc89808aa765. The current HEAD is f1301b630f68c952db38a00ee0ba9c17c39e2832.
  - Between the two commits only `paper/draft.tex` changed. Nothing under `src/indep/` or `saw/src/lattices/` changed (`git diff --stat`).
  - The comparisons in §2 are against the draft at f1301b63.
- **Logs:** `results/final-verification-2026-12-04-logs/` (23 small text files).

**Source hashes (sha256, first 16 hex):**
| file | sha256 |
|---|---|
| autom_w.c | 424c84c66884fb88 |
| planar_w.c | 1c281b963c9c7d8a |
| planar_free.c | 3da09aea2296b994 |
| psi_bb.c | 177bbb83bcc5d629 |
| psi_j_iv.py | d38e3f0eeff902db |
| xi_exact.py | a79a117160097f26 |
| arch/psi_arch.py | 90712ad4e065b2d5 |

`src/indep/arch/arch_free.c` and `src/indep/arch/rotcheck.py` are new today; their final versions are in the tree.

## 1. Per-node factors

### 1a. Method
- **Candidates.** Each candidate is P_d = ⌈2^40 · max_{k≤d} ξ_q(k) · (1+δ)⌉. ξ is computed in mpmath at 60 digits from (1−t)(1+λ(1−t)^k) = kt, with δ = 2e−5 (Z²) or 1e−5 (honeycomb, triangular).
- **Proofs.**
  - **Z²:** `xi_exact.py` gives an exact rational proof of ξ(k) ≤ P_k for k = 1, 2, 3. `psi_bb` gives an outward-rounded branch and bound on the full cube [0,1]^d, d = 1, 2, 3, with no reduction lemma.
  - **Honeycomb and triangular:** `psi_j_iv.py` (mpmath iv, 60 bits), driven by `arch/psi_arch.py`. Mode 0 is checked against P_1, and mode j (Ψ^{(j)} on [0,1]²) against P_{j+1}. Together with Lemma 3.2 (two-value reduction) and monotone P, this gives α(d) ≤ P_d/2^40.
  - **Honeycomb needs no lemma:** Ψ^{(1)} = Ψ_2, so mode 1 is a full-square bound.

**Commands:**
```
python3 src/indep/arch/psi_arch.py 1031 200 14201 10000 2 1e-5      # honeycomb
python3 src/indep/arch/psi_arch.py 1443 1000 4297 2500 5 1e-5       # triangular
./psi_bb d 51 20 P                                                  # Z^2, d = 1,2,3
python3 -c "from xi_exact import check; ..."                        # Z^2, k = 1,2,3 (see log xi_z2.log)
```

### 1b. My own P values [verified: interval / exact arithmetic, as stated]

**Z², λ = 51/20, q = 8059/5000.** P = 424017567600, 452226639256, 452284628893, with P_4 = P_3 used only for the root row.

| check | result | time / boxes |
|---|---|---|
| xi_exact, k = 1, 2, 3 | PASS, slack 2.0e−5 each | ≤ 0.3 s |
| psi_bb, full cube, d = 1 | PASS | 1255 boxes |
| psi_bb, full cube, d = 2 | PASS | 6.4e5 boxes, 0.2 s |
| psi_bb, full cube, d = 3 | PASS | 4.46e8 boxes, 130 s |

The best points are the equal patterns, with values 0.3856340185, 0.4112895066 and 0.4113422468.

**Honeycomb, λ = 1031/200, q = 14201/10000.** P_1 = P_2 = 599323273694.

| mode | result | detail | time |
|---|---|---|---|
| 0 | PASS | | <1 s |
| 1 (full square) | PASS | 1.41e6 boxes; best point (0, 0.7127), i.e. ξ(1) > ξ(2) | 159 s |

**Triangular, λ = 1443/1000, q = 4297/2500.** P = 298894319882, 328415610776, 334486181379, 334486181379, 334486181379.

| mode | result | detail | time |
|---|---|---|---|
| 0 | PASS | | 0 s |
| 1 | PASS | 3.07e6 boxes | 347 s |
| 2 | PASS | 4.14e6 boxes | 489 s |
| 3 | PASS | best point (0.3249, 0) | 398 s |
| 4 | PASS | | 4 s |

The maxima are ξ(1), ξ(2), ξ(3) (ξ(3) > ξ(4) > ξ(5)), as Lemma 3.2 / SSŠY predict.

### 1c. The paper's P values are valid [verified: same tools]

Every value is checked against the paper's Table 2.

**Z²** (psi_j_iv, two-value route):
| mode | target | result | slack | time |
|---|---|---|---|---|
| 0 | 424009119343 | PASS | 7.5e−8 | 2 s |
| 1 | 452308086358 | PASS | 2.0e−4 | 17 s |
| 2 | 452366100622 | PASS | 2.0e−4 | 26 s |

The earlier round also proved these on the full cube with psi_bb.

**Honeycomb:**
| mode | target | result | slack | time |
|---|---|---|---|---|
| 0 | 599317316963 | PASS | 6.1e−8 | |
| 1 | 599329303310 | PASS | 2.2e−5 | 101 s |

**Triangular:**
| mode | target | result | slack | time |
|---|---|---|---|---|
| 0 | 298891356677 | PASS | 8.6e−8 | |
| 1 | 328418935448 | PASS | | 179 s |
| 2 | 334489580206 | PASS | | 236 s |
| 3 | 334489580206 | PASS | | 240 s |
| 4 | 334489580206 | PASS | | 3 s |

## 2. Exact weighted certificates and controls [verified: exact unsigned 128-bit check P_deg(s)(M′x)_s·2^20 ≤ (2^20−1)·2^40·x_s on every non-root state]

**Commands:**
```
gcc -O2 -fopenmp src/indep/autom_w.c  -o autom_w  -lm; OMP_NUM_THREADS=2 ./autom_w 26 P1 P2 P3
gcc -O2 -fopenmp src/indep/planar_w.c -o planar_w -lm; OMP_NUM_THREADS=2 ./planar_w wcert hc 30 1031 200 14201 10000 P1 P2
                                                      OMP_NUM_THREADS=2 ./planar_w wcert tri 16 1443 1000 4297 2500 P1..P5
gcc -O2 -fopenmp src/indep/arch/arch_free.c -o arch_free -lm; ./arch_free wcert ../saw/src/lattices/{honeycomb,tri}.lat {01,03421} K P...
```

`arch_free` is a third, new program written today from the paper's §§5–6 spec. It reads the `.lat` file, takes one root per vertex class, uses translation lumping only, and has its own build, its own check and a replay harness.

| case | program | states | edges | non-root deg | float ρ | exact max ratio | result | time | RSS |
|---|---|---|---|---|---|---|---|---|---|
| Z² k=26, 51/20, own P | autom_w | 93,605,397 | 188,496,309 | ≤ 3 | 0.999575146 | 0.999575152 | **PASS** | 235 s | ≈5 GB |
| Z² k=26, paper P | autom_w | same | same | | 0.999750846 | 0.999750849 | **PASS** | 215 s | |
| hc K=30, 1031/200, own P | planar_w (root A) | 9,037,594 | 14,496,201 | ≤ 2 | 0.999932890 | 0.999932891 | **PASS** | 52 s | 0.56 GB |
| hc K=30, own P | arch_free (roots A, B) | **11,915,750** | 19,187,868 | ≤ 2 | 0.999932890 | 0.999932891 | **PASS** | 76 s | 0.87 GB |
| hc K=30, paper P | planar_w | 9,037,594 | | | | 0.999941557 | **PASS** | 37 s | |
| tri K=16, 1443/1000, own P | planar_w | 9,070,213 | 23,932,692 | ≤ 5 | 0.999588700 | 0.999588953 | **PASS** | 45 s | 0.60 GB |
| tri K=16, own P | arch_free | 9,070,213 | 23,932,692 | ≤ 5 | | 0.999588701 | **PASS** | 44 s | |
| tri K=16, paper P | planar_w | | | | | 0.999598836 | **PASS** | 40 s | |
| **control** Z² λ=2.553, q same | autom_w | | | | 1.000134130 | 1.000134131 | FAIL (79.6M states), as expected | 225 s | |
| **control** hc λ=5.16, q same | planar_w | | | | 1.000239375 | 1.000239376 | FAIL (7.79M states), as expected | 33 s | |
| **control** tri λ=1.445, q same | planar_w | | | | 1.000411887 | 1.000411888 | FAIL (7.77M states), as expected | 41 s | |

**Notes on the table.**
- In every run, no edge enters a root. The controls use P ≈ ξ·(1+1e−5…2e−5), so their failure is a genuine ρ > 1 of the weighted matrix, not an artefact of loose bounds.
- **Root rows.** autom_w also checks the root row, with P_4 = P_3. That row is irrelevant: the root has no in-edges. planar_w gives the root the trivial P_D = D·2^40. arch_free excludes the roots, as Cor. 5.2 does.

**Walk counts.**
- **Z²:** autom_w's a_n for n ≤ 16 equal the brute-force sequence ending 2178032, 5325240. Two brute programs agree with it (`brute.c`, and `arch_free brute square.lat 120 16`).
- **Honeycomb K = 30:** the arch_free replay harness enumerates every free walk from both classes, 502,254,267 nodes each. It found 0 rejected free steps, 0 state mismatches and 0 degree violations. a_n = c_n for n ≤ 29. At n = 30 the automaton gives a_30 = 228,496,782 > c_30 = 228,344,181; this is a valid over-count, and `planar_free brute` gives the same c_30.
- **Triangular K = 16:** the harness enumerates 111,031,176 nodes, with 0 / 0 / 0, and a_n = c_n for n ≤ 14.
- **Negative control:** with the kill comparison reversed in the enumerator only (`CTRL=1`), the harness reports thousands of rejections and degree violations, so it can detect errors.

**Unweighted growth (float power iteration):**
| lattice | unweighted ρ(M) | λ_c(Δ′) |
|---|---|---|
| Z² | 2.4336054419 | 2.52850 |
| honeycomb | 1.8344654501 | 5.08352 |
| triangular | 3.2948492253 | 1.43485 |

**Float thresholds [heuristic: float power iteration].**
- **Z²**, at q = 8059/5000 with float α: ρ(λ = 2.5523) = 0.99998375 and ρ(2.5525) = 1.00002100, so λ* ≈ 2.55239.
- **Honeycomb**, q = 1.4201: λ* = 5.15634 (`planar_w lam`).
- **Triangular**, q = 1.7188: λ* = 1.44402.

## 3. Comparison with paper/draft.tex (HEAD f1301b63)

**Table 1:**
| number in paper | source of my number | match |
|---|---|---|
| Z² k = 26, 93,605,397 states, q = 8059/5000, λ = 51/20 | autom_w build; PASS | yes |
| honeycomb K = 30, 11,915,750 states, "two root states, one per sublattice" | arch_free with roots A and B: exactly 11,915,750 reachable states; PASS | yes (and the caption is now accurate) |
| triangular K = 16, 9,070,213 states | planar_w and arch_free, both 9,070,213; PASS | yes |

**Table 2 (P values):**
| number in paper | source of my number | match |
|---|---|---|
| Z² 424009119343, 452308086358, 452366100622 | §1c, all PASS | yes |
| honeycomb 599317316963, 599329303310 | §1c, PASS | yes |
| triangular 298891356677, 328418935448, 334489580206 | §1c, PASS (modes 2–4 against 334489580206) | yes, see wording item 1 |
| families: Z² j = 1, 2; honeycomb j = 1; triangular j = 1..4 | these suffice: d ≤ 3, 2, 5 respectively, and Lemma 3.2 needs j ≤ d−1 | yes |

**§7 "Certificates":**
| number in paper | source of my number | match |
|---|---|---|
| max ratios 0.99975 / 0.99994 / 0.99960 (with the paper's P) | 0.999750849 / 0.999941557 / 0.999598836 | yes |
| "second program … certifies every row; on the honeycomb lattice from one root, other sublattice by the 180° rotation" | planar_w: root A only, PASS. The rotation by π about an edge midpoint is orientation-preserving, swaps the classes and preserves the rotation system, so it preserves the rule [proved by inspection]. Brute counts are equal from A and B up to n = 30. arch_free also certifies both roots directly. | yes |
| second program validated against brute force "up to 16, 29 and 14" | Z² 16; honeycomb equality through 29 (n = 30 is an over-count); triangular 14 | yes |
| first program "16, 14, 11" | not rechecked; that is the other program's validation | — |

**§7 "Floating-point thresholds":**
| number in paper | source of my number | match |
|---|---|---|
| λ* 2.5524 (Z², k = 26, q = 1.6118) | 2.5523 < λ* < 2.5525 | yes [heuristic] |
| λ* 5.1563 (honeycomb, q ≈ 1.4201) | 5.15634 | yes [heuristic] |
| λ* 1.4440 (triangular, q ≈ 1.7188) | 1.44402 | yes [heuristic] |
| "within 0.09 %, 0.03 %, 0.07 %" | 0.090 %, 0.026 %, 0.069 % | yes |
| unweighted bounds 2.43361, 1.83447, 3.29485 | 2.4336054, 1.8344655, 3.2948492 | yes |
| λ_c(Δ′) = 2.5285, 5.0835, 1.4348 | 2.52850, 5.08352, 1.43485 | yes |

**Other numbers:**
| number in paper | source of my number | match |
|---|---|---|
| non-root degrees ≤ 3 / ≤ 2 / ≤ 5 (§6) | degree histograms | yes |
| triangular rank string at K = 10: 03421 gives 3.3614, against 3.3611 for 01432 | arch_free: 3.3613637, 3.3610723 | yes |
| "λ* ≈ 2.557 at k = 28" | not checked (no k = 28 run) | — |

**Wording items (no numerical mismatch):**
1. **Table 2, triangular row.** The label "P_3, P_4, P_5:" stands before the first of the three numbers, so it reads as if 298891356677 were P_3. The intended meaning is P_1 = 298891356677, P_2 = 328418935448, P_3 = P_4 = P_5 = 334489580206. Suggest: "298891356677, 328418935448, 334489580206 (= P_3 = P_4 = P_5)".
2. **§7 ratios.** They are for the paper's P values. With tighter P values (mine, δ = 1e−5…2e−5) the ratios drop to 0.999575 / 0.999933 / 0.999589, so all three certificates have about 4e−4 / 7e−5 / 4e−4 of headroom against the 1 − 2^−20 threshold. This is optional to mention.
3. **Honeycomb "up to 30".** The earlier draft said "up to 30". The current draft's "29" is correct, because a_30 > c_30 at K = 30.

## 4. Proof read (Part A, as far as it got; general-lattice statements, §§2–6) [proved = re-derived by me]

I re-derived the following and found them correct:
- Lemma 2.1 (one step).
- Theorem 2.2 (history-dependent identity), including the Λ_i ↔ index-0 kills correspondence and preservation of frozenness.
- Lemma 2.3 (restriction to induced subgraphs, T_G ⊆ T⁺(v), c_G ≤ c).
- Lemma 3.1 (MVT + Hölder; |∂_i f| = G(F)^{1/2} t_i^{1/2}).
- Lemma 3.2 (two-value reduction, every d): g″ = p y^{p−2}(1−y)((p−1)−py), unimodal g′, at most one entry at the smaller value, j ≤ d−1. For d = 5 the families j = 1..4 are exactly what is needed.
- Theorem 4.1: depth bookkeeping, D = 0 at frozen and childless nodes, monotonicity in d and λ, constant K.
- Lemma 5.1 / Cor. 5.2, including the new explicit C.
- Lemma 5.3 (memory ≥ 2; kills only tested when v_{i−1}, v_i, v_{i+1} are stored; lumping needs invariance only at i ≥ 1).

**Root handling.** Non-root nodes have ≤ deg − 1 children, because the back neighbour is excluded by (a). The root needs only α(Δ) < ∞. All programs check that no transition enters a root. **No break found.**

**Archimedean-lattice applicability.** Part B was dropped on the lead's instruction; these findings come from `src/indep/arch/rotcheck.py` and `arch_free.c`.

- **(a) Soundness does not need planarity.** It needs only an order on N(v_i), for i ≥ 1, that is a function of (class, in-edge, out-edge) and invariant under the lumping group. The rotation system matters only so that the stated rule is the one computed.
  - The `.lat` embeddings are integer deformations, and their edge lists are *not* in angular order.
  - The atan2 order of the integer displacement vectors is certified to be the planar rotation system for all 11 files: V − E + F = 0 on the quotient torus, every face closed and simple in the plane, and vertex types as named [verified: rotcheck.log].
  - The paper or archive should state the per-class ccw edge order explicitly. A phrase like "position 1 = sharpest right turn" has no uniform geometric meaning on non-edge-transitive lattices.
- **(b) 4.6.12 has vertices of both orientations** (types 4.6.12 and 4.12.6 occur). So a ccw rank rule is not invariant under the full automorphism group. Free-walk counts from the two orientation classes differ: rank 01 at n = 22 gives 1,358,885 vs 1,362,471 nodes.
  - Required: lump by translations (or by orientation-preserving automorphisms only), and take one root per orbit of the lumping group. Cor. 5.2 needs all v.
  - Snub hexagonal 3.3.3.3.6 is chiral. The certificate covers the abstract graph whichever enantiomer the file uses, but the stated rank string refers to that file's orientation.
- **(c) Degree 4 and 5.** Non-root nodes have d ≤ 3 or ≤ 4, so P_1..P_{Δ−1} are needed, with families j = 1..Δ−2.
  - `psi_j_iv.py` handles every j (it is generic in j). It was run here with j up to 4.
  - If P_d is shortcut as P_{d−1} because ξ(d) < ξ(d−1), the family j = d−1 must still be checked against it. The triangular runs above do this.
- **(d) Validation runs, small K, `harness1.log`.** Replay harness with 0 rejections / 0 state mismatches / 0 degree violations on 4.8.8, 3.12.12, 4.6.12, kagome, 3.4.6.4, 3.3.3.3.6, 3.3.3.4.4 and 3.3.4.3.4. Every class is a root, and a_n ≥ c_n everywhere.

**Reproducibility.** Rerunning everything takes about 50 min on this machine: the 3-D psi_bb and the triangular 2-D interval runs dominate, plus ≈ 4 min per Z² certificate at ≈ 5 GB.
