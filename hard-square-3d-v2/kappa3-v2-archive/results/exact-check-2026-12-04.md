# Third check of κ₃ ≤ 1.4377386434: referee report + exact-integer certificate (2026-12-04)

Checker: Claude (fresh hostile referee subagent). Code: `src/exact/` (`tube_exact.c`, `validate_small.py`,
`verify_exact.py`), written from the theorem statement only; `src/diagtube.c` and `src/indep/` were **not** read.
Base commit e1a141c. Machine: cloud container (x86_64), 1 thread, peak RSS 2.39 GB.

## Verdict

- **Theorem [proved]** (own proof below): for a ≥ 1, B even, N = aB, κ₃^{2N} ≤ λ_max(MMᵀ). The note's proof, with the
  G1/G2 fixes, is correct. Remaining issues are presentational only (P1–P4 below). No gap affects the statement.
- **Certificate [verified, exact integer arithmetic]**: for v = v66.bin (SHA-256 ce319d05…abbed),
  R = max_s (MMᵀv)_s / v_s = 1412601577155889005377 / 6267064320 = 225400842408.441885175513883…,
  R^{1/72} ∈ (1.437738617456067, 1.437738617456068]. Exact check **1.4377386434^72 ≥ R: true** (margin 1.3·10⁻⁶
  relative on the 72nd power). **κ₃ ≤ 1.4377386434 confirmed**; the same vector even certifies **κ₃ ≤ 1.4377386175**
  (smallest 10-decimal d with d^72 ≥ R).

## Part 1 — own proof

Notation: u = x+y, v = x−y; xy-moves are (Δu,Δv) = (±1,±1), z-moves (0,0,±1). I(G) = independent sets.

**Lemma 0 (the only input inequality).** If a finite R ⊂ Z³ tiles Z³ by translates, then κ₃^{|R|} ≤ |I(R)|.
*Proof.* Let Λ_n be the n-box. Restriction is an injection I(Λ_n) → Π_tiles I(tile ∩ Λ_n), and |I(A)| ≤ |I(R)| for
A ⊆ tile ≅ R. At most (n+2·diam R)³/|R| tiles meet Λ_n, so log|I(Λ_n)| ≤ ((n+2d)³/|R|) log|I(R)|; divide by n³. ∎
(Shearer's lemma gives the same for every finite R, without tiling.)

**Free region.** R(U,V,Z) = {0 ≤ u < 2U, −V ≤ v ≤ V, 0 ≤ z < Z, u ≡ v mod 2}, |R| = U(2V+1)Z. It is a fundamental
domain of Γ₀ = ⟨(U,U,0), (V+1,−V,0), (0,0,Z)⟩ [checked by hand: in (u,v), the generators are (2U,0) and (1,2V+1); column
u = c is covered by the translates of the intervals [−V,V] + k(2V+1), k ∈ Z, each exactly once, with the right parity],
so Lemma 0 gives κ₃^{U(2V+1)Z} ≤ |I(R)|.

**Step 1 (u-layers).** Layers u = c: sites (v,z), v ≡ c; no edges inside except along z; edges only between c, c+1
((v,z) ~ (v±1,z)). Layers c, c+2 have the same site set and the relation "|v−v'| = 1, same z" is symmetric, so with
P = even→odd compatibility, odd→even is Pᵀ and |I(R)| = 1ᵀ(PPᵀ)^{U−1}P1 ≤ D_E D_O λ(PPᵀ)^{U−1} (D = numbers of layer
states). PPᵀ is PSD, so λ(PPᵀ)^a ≤ tr (PPᵀ)^a = |I(S)| for every a ≥ 1, where S = slab with u taken mod 2a
(identification (x,y,z) ↦ (x+a,y+a,z)), v ∈ [−V,V], z ∈ [0,Z). Combining and letting U → ∞ (V, Z fixed):
**κ₃^{a(2V+1)Z} ≤ |I(S)|** for every V, Z. (No parity condition on a.)

**Step 2 (z-layers of S).** Layer W = {(u mod 2a, v ∈ [−V,V])}, inner edges = xy-moves; T(w,w') = [w ∩ w' = ∅],
symmetric. |I(S)| = 1ᵀT^{Z−1}1 ≤ D_W ρ(T)^{Z−1}. T is symmetric but **not** PSD (one site: [[1,1],[1,0]]), so the
trace bound needs an even exponent: ρ(T)^B ≤ tr T^B = |I(S_B)| for **B even** (z taken mod B). Z → ∞:
**κ₃^{a(2V+1)B} ≤ |I(S_B)|** for every V.

**Step 3 (v-layers of S_B).** Layer v = c is {(u ≡ c mod 2, u mod 2a; z mod B)}: a lines, each a cycle C_B, no other
inner edges — exactly the E-layer (c even) / O-layer (c odd). Edges between v = c, c+1: (u,z) ~ (u±1,z). So E-line i
(u = 2i) meets O-lines i (u = 2i+1) and i−1 (u = 2i−1) at equal z, i.e. M(s,t) = [∀i: s_i ∩ (t_i ∪ t_{i−1}) = ∅]
(matches the computed tube), and O→E is Mᵀ by the same symmetry. 2V+1 layers, 2V transfers:
|I(S_B)| = 1ᵀ(MMᵀ)^V 1 or 1ᵀ(MᵀM)^V 1 ≤ L_B^a λ(MMᵀ)^V. V → ∞: **κ₃^{2aB} ≤ λ(MMᵀ) = σ_max(M)².** ∎

Where parity is used: only B even (Step 2). The u-period 2a is automatically even; a may be odd. Periodic regions
are never assumed to satisfy κ₃^{|R|} ≤ |I(R)|; that is *derived* for S and S_B from the free region (it is false for
non-bipartite tori, e.g. odd B). Corollary: κ₃^{2NL} ≤ λ^L ≤ tr (MMᵀ)^L = |I(Z³/⟨(a,a,0),(0,0,B),(L,−L,0)⟩)|.

### Remarks on the note (presentational, none affects the theorem)
- P1. Step 1 "I(R) = 1ᵀ(PPᵀ)^U … (boundary vectors)" is informal; exact form 1ᵀ(PPᵀ)^{U−1}P1 ≤ D_E D_O λ^{U−1}.
- P2. The sentence "log κ₃ = lim (1/2|L|) log λ(PPᵀ) as V, Z → ∞" and the van Hove claim in the header are superseded
  by G1 and should be deleted rather than kept beside the fix (the joint limit is never needed and not proved there).
- P3. Step 2 "limsup_V" should read "for every V" (after G1 the inequality is pointwise in V).
- P4. Step 3: "D_v λ^{V+1}" is valid (λ ≥ 1) but the exact count is V transfers (G2). The constant should be named
  (L_B^a).
- The G1 lattice ⟨(U,U,0),(V+1,−V,0),(0,0,Z)⟩ is correct (checked above); the Shearer alternative is also valid.

## Part 2 — exact recheck

**Program** (`tube_exact.c`): variable elimination around the cycle of 2a lines with the single wrap output line fixed
(loop over τ = its rank), one line at a time, 18 values each; Mᵀ and M as F₋₁, F₊₁ with
F_δ(x)(y) = Σ_x Π_i [x_i ⊥ y_i][x_i ⊥ y_{i+δ}]. Exact build: `unsigned __int128`; float build: power iteration.
Input scaling: every float32 entry is m·2^{e−24} (m 24-bit integer); with K = 24 − e_min = 37 all V_s = v_s·2^K are
integers < 2^43 (each conversion round-trip checked). Worst case w < 2^{43+2·25.1} < 2^94, no overflow (guarded).

**Validation [verified]** (`validate_small.py`, log below):
- Exact equality of C Mᵀv and MMᵀv with a dense M built from the theorem text, 3 random 60-bit vectors each,
  (a,B) ∈ {(1,2),(1,4),(2,2),(2,4),(3,2),(3,4),(1,6),(2,6)}.
- Geometry: |I(Z³/⟨(a,a,0),(0,0,B),(L,−L,0)⟩)| built from (x,y,z) with six axis neighbours (exact Cramer lattice test,
  brute-force backtracking count) = tr((MMᵀ)^L), 11 cases, e.g. (2,4,2): 188231; (3,2,2): 12719.
- Floats: a=3,B=4: 1.4427693344 (dense eig); a=4,B=6: 1.4385724482 (25 power iterations, CW bracket closed);
  a=5,B=6: 1.4380010847 (30 iterations, CW bracket closed). All agree with results/diagtube-2026-12-04.md.

**Certificate run** (a = 6, B = 6, 34,012,224 states; 53 s single thread, peak RSS 2.39 GB):
- all 34,012,224 entries finite and > 0 (min 9.51e−5), exponent range [−13, 6];
- argmax by 80-bit long double ratios (relative error < 2⁻⁶²), all s within 10⁻¹² of the max kept as candidates
  (3: indices 13311898, 13516018, 13521850, equal V = 100273029120, w = 22601625234494224086032) — a sound filter;
- `verify_exact.py`, exact Python integers: (a) printed V = float32·2^37 for every candidate/sample; (b) Σ_t y_t =
  1398811746481588732274960 equals Σ_s V_s Π_i c(s_i|s_{i+1}) computed independently (end-to-end check of the Mᵀ pass on
  the full vector); (c) for the 3 candidates and 5 sample indices, w_s equals Σ_{s'} V_{s'} Π_i c(s_i|s'_i|s_{i+1}|s'_{i+1})
  (product formula for the entries of MMᵀ — a fourth, structurally different evaluation); (d) R and the root check.

| | value |
|---|---|
| R (exact) | 1412601577155889005377 / 6267064320 |
| R (decimal) | 225400842408.441885175513883… |
| R^{1/72} | 1.437738617456 (in (1.437738617456067, 1.437738617456068]) |
| 1.4377386434^72 ≥ R | **true** |
| diagtube float32-upward bound | 225401135016.26892 ≥ R ✓ |
| src/indep double-upward bound | 0x1.a3d77f454389ep+37 = 225400842408.44232 ≥ R ✓ (consistent, 4·10⁻¹⁵ rel.) |

**Bound: κ₃ ≤ 1.4377386434 [verified, exact]; sharper from the same vector: κ₃ ≤ 1.4377386175.**

## Incident
During the certificate run (2.39 GB, within the 3 GB allowance) the container's memory cgroup ran out and the OOM
killer terminated the concurrently running `diagtube` job (anon RSS 11.67 GB at kill time, more than the ~10.5 GB
expected). That job must be restarted by its owner session.

## Logs
validate_small.py:
```
(1) a=1..3, B=2,4 and (1,6),(2,6): C apply == dense (all 8 cases)
(2) (a,B,L) = (1,2,1):7 (1,2,3):199 (1,4,2):743 (2,2,1):35 (2,2,2):611 (2,4,1):743 (3,2,1):199
    (3,2,2):12719 (2,4,2):188231 (1,6,2):18995 (3,4,1):18995 — all = tr((MMᵀ)^L)
ALL OK
```
tube_exact exact 6 6: `exponent range [-13,6], K=37, max V < 2^43; M^T done 27.6s; M done 52.2s; candidates 3`
verify_exact.py: `(a) ok (b) ok (c) ok; 1.4377386434^72 >= R : True (margin 1.299e-06); ALL CHECKS PASSED` (25 s).
