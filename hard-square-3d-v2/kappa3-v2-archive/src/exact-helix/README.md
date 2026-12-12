# exact-helix — independent exact checker for the helical diagonal tube

Written by the independent checker (Claude), 2026-12-07, from the lattice statement and the
vector-file format only. The lead's `src/diagtube*.c` were not opened. The elimination order
follows `../exact-mod/ringcert.c`, but the code is new.

## Geometry (derived, then checked from coordinates in `validate_helix.py`, section 1)
Γ = ⟨(a,a,0), (−c,−c,B)⟩ with B even. Z³/⟨Γ,(2,0,0)⟩ is bipartite: every generator has an even coordinate sum.
- E layer (v = x−y = 0): (i,i,z) ↦ line i mod a, height z ∈ [0,B). (i,i,z+B) − (−c,−c,B) = (i+c,i+c,z),
  so (i,i,B) ≡ (i+c,i+c,0). Internal edges are the z-edges (i,z)–(i,z+1) for z < B−1, plus the helical
  edge (i,B−1)–(i+c mod a, 0). The xy-moves change v, so they leave the layer.
- O layer (v = 1): (j+1,j,z) ↦ line j. It has the same internal edges.
- E (i,i,z) touches (i+1,i,z) = O line i and (i,i−1,z) = O line i−1. Going from O to E at v = 2, the
  translation (1,−1,0) identifies that layer with E, and O line j touches E lines j and j+1. That is Mᵀ.
- State index: Σ rank(m_i)·P^i, with non-cyclic masks and P = F_{B+2}. A state is valid iff no i has
  bit B−1 of m_i and bit 0 of m_{(i+c) mod a}. Only c mod a matters, since (a,a,0) ∈ Γ.

## helixcert.c
```
gcc -O3 -march=native -fopenmp -o helixcert helixcert.c -lm
helixcert cert  a B c vec.f32 [--K 1.44...]... [--round k] [--ties]
helixcert apply a B c vec.u64 out.u128      # W = M Mᵀ V exactly (zero on invalid states), for tests
helixcert power a B c iters out.f32         # integer power iteration, writes a test vector
helixcert estimate a B c                    # work and memory
```
`cert` does the following:
- It checks that the file has exactly P^a entries, that v = 0 (±0.0) on every invalid state, and that
  v > 0 and finite on every valid state.
- It scales to integers V = v·2^K. K is the least value that makes every entry an integer, so V is
  exactly the file's vector.
- It computes Y = MᵀV and W = MY exactly. The arithmetic is u128. Every partial sum is bounded by
  ΣV (pass 1) or ΣY (pass 2), and both totals are computed with overflow checks and required to be
  < 2^127. Y is stored in 8, 10 or 16 bytes per state, depending on whether ΣV is below 2^64, below
  2^80 or neither.
- It prints the exact R = max_s W_s/V_s over the valid states, as a fraction and reduced. The
  maximum is found by exact 192-bit cross-multiplication. It also prints R and R^{1/2N} in
  decimal, the argmax (the smallest index among ties, with masks shown), the minimum ratio
  (a lower bound on λ), and the least 10-decimal K with K^{2N} ≥ R. That K is checked with a
  bignum, and K − 1e-10 is checked to fail.
- `--K x` decides exactly whether x^{2N} ≥ R, which gives κ₃ ≤ x by the cover inequality and
  Collatz–Wielandt.
- `--round k` uses V = ⌈v·2^k⌉ instead. Any positive vector gives a valid bound, but the bound is
  then for that integer vector.
- `--ties` counts exact ties. It re-runs pass 2.

## Validation (`python3 -I validate_helix.py BIN_DIR SCRATCH [sections]`, `count_is.c` = brute-force IS counter)
1+2. The layer graphs, built from Z³ coordinates reduced mod Γ (Fractions), match the conventions above.
     The valid set matches the helix rule. M Mᵀ V from a dense M built from coordinates equals
     `apply`. This holds for 17 cases (a ≤ 5, B ≤ 6, c ∈ {−1,0,1,2,3}).
3. A brute-force count of #I(Z³/⟨(a,a,0),(−c,−c,B),(L,−L,0)⟩) equals tr((MMᵀ)^L). This was
   checked for 11 cases with c ≠ 0 included, with up to 48 sites. With third period (2L,0,0) instead,
   the count is tr((MMᵀ)^L Π^L), where Π shifts the lines by one. That differs from tr((MMᵀ)^L)
   unless the shift acts trivially, for example (3,4,1), L=1: 12377 against 18614.
4. Dense float power iteration reproduces the lead's values (4,4,0/1/2) and (2,8,1) to 10 digits.
5. The exact R from Python Fractions on dense M equals `cert`'s R and argmax.
6. For a = 5, 6, 7, sampled W_s by direct enumeration equal `apply`. This passed for (5,4,2),
   (6,4,1), (6,2,3), (7,2,2) and (6,4,0). The (5,6,1) run was stopped because Python was too slow.
7. The wide Y storage passes W(2^k V) = 2^k W(V), with ΣV up to 2^82.

The full output is in `validation-2026-12-07.log`. All six lead values lie inside this program's exact
[min ratio, R]^{1/2N} brackets.

## Cost on this machine
These are measured with 2 threads while the lead's jobs were running. A flat (6,6,1) vector
took 115 s and ~1.4 GB; that run did 6.9e10 u128 adds at ~6e8 adds/s. (5,8,c) needs 1.39e12 adds,
which is ~20× that work, or ~40 min at the same rate. Memory for (5,8,c) with 4 threads is
2.0 (v) + 4.0/5.0/8.1 (Y) + 1.4 (scratch) GB, that is ~7.4/8.4/11.5 GB.
