# Independent check of the diagonal-tube bound (referee, 2026-12-04)

Checker: Claude (independent subagent). Code: `problems/hard-square-3d/src/indep/` (written from the
theorem statement only; `src/diagtube.c` was not read or used). Base commit 8d8e1ff, VM with 4 cores.

## 1. Referee report on `notes/diagonal-tube-proof.md`

**Verdict: the theorem is correct [proved, modulo the presentational repairs below]. No gap that
affects the statement.**

Checked step by step:

- Coordinates u = x+y, v = x−y: the four xy-moves are exactly (Δu,Δv) = (±1,±1), z-moves (0,0,±1). Correct.
- Layer structure. u-layers: inner edges only along z; edges only between u = c and c±1. z-layers: inner
  edges are the xy-moves; consecutive z-layers joined by the identity. v-layers: inner edges only along z;
  v = c and c+1 joined by (u,z) ~ (u±1,z). In the u-periodic (period 2a), z-periodic (period B) region the
  v-layer for even/odd c is exactly the E/O-layer of the theorem. Correct.
- Step 1: PPᵀ is PSD, so λ(PPᵀ)^a ≤ tr(PPᵀ)^a for every a ≥ 1 (a may be odd: the u-period 2a is always
  even, i.e. the identification vector (a,a,0) preserves bipartiteness). The odd→even transfer is Pᵀ
  because both even layers have the same site set. Correct.
- Step 2: T_z symmetric, nonnegative; λ_max = spectral radius, and λ^B ≤ tr T_z^B needs B even. Correct,
  and the hypothesis is genuinely needed (see the odd-B experiment below).
- Step 3: |I(R_{a,B})| ≤ D·λ(MMᵀ)^V (2V+1 layers → 2V transfer steps; the note's exponent V+1 is a
  harmless overestimate). Final exponent: aB(2V+1)·log κ₃ ≤ log D + V log λ(MMᵀ), V → ∞ gives
  κ₃^{2aB} ≤ λ(MMᵀ). Correct.
- λ_max(MMᵀ) = σ_max(M)². Correct.

Presentational gaps (should be fixed before any write-up):

- **G1 (order of limits, Step 1).** The note states "log κ₃ = lim_{V,Z} (1/2|L|) log λ(PPᵀ)" and then
  sends Z → ∞ at fixed V. A joint limit does not by itself license that iterated step, and the joint limit
  itself is asserted, not proved. Neither is needed: for every finite V, Z use the pointwise inequality
  κ₃^{|R|} ≤ |I(R)| for the free region R_U = {0 ≤ u < 2U, |v| ≤ V, 0 ≤ z < Z}. Proof options:
  (i) R_U is a fundamental domain of the lattice ⟨(U,U,0), (V+1,−V,0), (0,0,Z)⟩ (I checked: every
  (u,v) with u ≡ v has a unique representative), so the standard subadditivity/tiling argument applies;
  or (ii) Shearer's lemma for any finite R. This gives (2V+1)Z·log κ₃ ≤ log λ(PPᵀ) for each V, Z, and then
  every later step is an inequality for fixed parameters followed by Z → ∞ (removes D_z), then V → ∞
  (removes D_v). The "limsup_V" in Step 2 then becomes "for every V".
- **G2.** |L| is not the same for the even and odd u-layers (V+1 vs V even values of v when V is even);
  use (2V+1)Z sites per pair of u-layers exactly. Harmless.
- **G3.** The literature pointer (Q. He, arXiv 2607.28810) was not verified by me [literature, unchecked].

Hostile checks run [verified]:

- **Exact layer decomposition.** For G_L = Z³/⟨(a,a,0),(0,0,B),(L,−L,0)⟩, built from (x,y,z) only
  (Hermite normal form representatives, six axis neighbours, generic frontier-DP count), |G_L| = 2NL and
  |I(G_L)| = tr((MMᵀ)^L) exactly, with M built literally from the theorem text, for
  (a,B,L) ∈ {(1,2,1..5), (1,4,1..4), (1,6,1..3), (2,2,1..4), (2,4,1..3), (3,2,1..3), (3,4,1..2), (2,6,1..2)}
  — 26 exact integer equalities, e.g. a=2, B=4, L=3: 62,590,067 = 62,590,067. (`check_tube.py`)
- **Bound ≥ κ₃ for even B** [verified, floats]: every case computed (a=1..6, B=2..10, 17 cases; §2 and
  `check_tube.py` output) gives a value ≥ 1.4377386 (smallest: a=6, B=6), above the FLM lower bound
  1.4365871627, as the theorem requires.
- **Parity hypothesis is essential** [verified, floats]: with odd B (not covered by the theorem) the
  same formula gives a=2,B=3: 1.43284; a=3,B=3: 1.42751; a=4,B=3: 1.42672 — **below** κ₃ ≥ 1.43658. So
  the "B even" requirement in Step 2 is doing real work, and the theorem correctly imposes it.

## 2. Independent program and agreement

`tubecheck.c`: cuts the 2a-cycle of lines (out_{a−1} – in_0 – out_0 – … – in_{a−1}) by fixing two
output lines, then contracts the input lines one at a time (tensors with a−1 line indices). Cross-checked
against a dense literal M (numpy) on 11 cases (a ≤ 6, B ≤ 8): (MMᵀv) agrees to relative error 0.
(`test_tubecheck.py`)

| a | B | main session | independent | method |
|---|---|---|---|---|
| 3 | 4 | 1.4427693 | 1.4427693344 | dense eigvalsh + tubecheck |
| 4 | 6 | 1.4385724 | 1.438572448212 | tubecheck power, RQ = CW to 12 d. |
| 5 | 6 | 1.43800108 | 1.438001084661 | tubecheck power, RQ = CW to 12 d. |
| 3 | 10 | 1.43917770 | RQ 1.439177700915 (CW bracket [1.4391775, 1.4391779] at 10 its) | tubecheck power (stopped on wrap-up) |
| 4 | 8 | 1.43795983 | not run (cancelled on wrap-up) | — |
| 6 | 6 | 1.4377386131 | rigorous ≤ 1.437738617457 (below) | tubecheck cert |

Other small values (dense, floats): a=2,B=8: 1.4455898; a=3,B=6: 1.4401009; a=4,B=4: 1.4409979;
a=6,B=2: 1.4675672.

## 3. Rigorous certificate for a = 6, B = 6 (N = 36)

`tubecheck cert` computes y = Mᵀv and then (My)_s / v_s with every floating-point operation rounded
upward (fesetround(FE_UPWARD) in every thread; all summands nonnegative, so every stored value is ≥ the
exact one), and returns R ≥ max_s (MMᵀv)_s / v_s ≥ λ_max(MMᵀ) (Collatz–Wielandt; checks v > 0 first).
`kappa_bound.py` converts R to a decimal d with d^{72} ≥ R checked in exact rational arithmetic.

- Vector: main session's `v66.bin` (float32, 34,012,224 entries, E-layer compact order),
  sha256 ce319d05be92c2ce49432bc51f515f7e36b00dd55ffed1236ecc3b12171abbed; min v = 9.51e−5, max v = 45.15.
- Code: tubecheck.c sha256 946275f43f1574d9b905a473abb78239d1951837c0fc1153fb1c8b9f4ce36f2c.
- Run: 3 threads, 19 s, 2026-12-04, VM (4 cores).
- R = 0x1.a3d77f454389ep+37 = 225400842408.44232 (nearest-rounding recomputation: 225400842408.44193;
  difference 1.8e−15 relative, as expected).
- **κ₃ ≤ R^{1/72} ≤ 1.437738617457** [verified: rigorous floating-point certificate, conditional on the
  theorem and on the correctness of tubecheck.c, which was tested as above].
- For comparison: FLM 2010 upper bound 1.43781634614 [literature]; the new value is lower by 7.8e−5.
  The main session's Rayleigh value 1.4377386131 is a float lower estimate of the same λ^{1/72}, so the
  certificate is within 4.4e−9 of the true tube value.

Reproduce: `problems/hard-square-3d/src/indep/run_cert.sh 6 6 <path>/v66.bin 3`.

Not done (cancelled by the main session's wrap-up): a=4,B=8 float run, the a=5,B=8 certificate (the code
supports it: ~2.9 GB, est. 15–30 min on one core).
