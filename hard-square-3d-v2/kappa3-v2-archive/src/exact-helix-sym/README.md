# exact-helix-sym — exact certificate on a rotation-compressed vector

Written by an independent checker (Claude) on 2026-12-07. It was written from `notes/helical-tube-proof.md`, the compressed file format and `../exact-helix/helixcert.c`, whose conventions it keeps. The lead's operator code (`diagtube_helix_sym.c`, `diagtube_helix.c`) was not opened.

## What it computes
Given a float32 vector v on the stored tuples of the compressed layout, `helixsym cert` computes the exact Collatz–Wielandt number

R = max over valid s of (M Mᵀ V)_s / V_s.

The vector V is made of integers in one of two ways:
- exact mode: V = v·2^K, with the least K, the same rule as helixcert;
- `--round k`: V = ⌈v·2^k⌉.

Then κ₃ ≤ R^{1/2N}. On the same vector this is the same number that `helixcert cert` computes on the expanded full layout. The program prints R as a reduced fraction, the argmax, the min ratio, and the least 10-decimal K with K^{2N} ≥ R, decided with a bignum. `--K x` decides x^{2N} ≥ R exactly.

## Format (as given by the lead; checked)
- Masks: B-bit masks with no two adjacent bits on the path. They are ranked by increasing mask (P = F_{B+2}; 21 for B = 6).
- Full index: Σ d_i P^i. This is exactly helixcert's reader: `index = Σ rank(m_i) P^i`, with line 0 as the lowest digit. It does not differ.
- Stored tuples: the tuples with d_0 = m = max d_i, stored at OFF[m] + Σ_{i≥1} d_i (m+1)^{i−1}. The total for (7,6) is 302,221,931 entries.
- Validity rule: helixcert's.

The following agree with the lead's own logs:
- Valid stored counts. (6,6,3) gives 6,306,019 and (7,6,3) gives 97,871,042, as in the lead's `[sym]` lines **[verified]**.
- Checks on the lead's real (7,6,3) file `/home/user/scratch/v76c3.bin`, mtime 2026-12-07 12:21 UTC, written by the running job **[verified, `helixsym check`, unchanged mtime before and after the read]**:
  - 0 non-zero invalid entries and 0 non-positive valid entries;
  - 0 orbit mismatches among the 85,766,121 stored tuples whose maximum occurs more than once;
  - exact scale K = 36; valid entries range over 2^18.7.

## Algorithm (how it avoids anything of size P^a)
The program uses rotation ρ: (ρd)_i = d_{i−1}. M(ρs,ρt) = M(s,t) and validity is ρ-invariant, so for invariant V both Y = MᵀV and W = MY are invariant. They are computed only at stored tuples. A value at an arbitrary tuple is read through `canon()`, which rotates the first maximal digit to position 0.

Both passes are the contraction

G(y) = Σ_x F(x) ∏_j c(x_j,y_j) c(x_j,y_{j−1}),

where:
- pass 1: x = s, y = t, F = V;
- pass 2: x_j = t_{−j}, y_j = s_{−j}, F = Y.

In both passes y_0 is the stored tuple's first digit. For each m, the block G(m, y_1..y_{a−1}) with all y_j ≤ m is accumulated over units (x_0, x_{a−1}) = (u, z), u ∈ A(m):
1. Step 1 sums x_1 over K(m, y_1). Its reads go through `canon()`.
2. Steps k = 2..a−2 sum x_k over K(y_{k−1}, y_k).
3. A final masked add over (y_{a−2}, y_{a−1}) uses c(z,·) and c(u,·).

Memory and storage:
- The live memory is one block of (m+1)^{a−1} ≤ P^{a−1} u128 and two P^{a−2} u128 tensors.
- Pass 1 writes the block into the compressed Y array, with 0 on invalid tuples.
- Pass 2 only scans W/V on the block, so W is never stored.

Checks built in:
- input zero/positivity;
- rotation invariance of the input. Each stored tuple is checked against the next rotation that also has its maximum in front, so the whole orbit is covered by transitivity. A failure is refused unless `--force` is given.
- the same orbit check on the computed Y. This is a free consistency test of pass 1.

What I know of the lead's approach is only the storage format. From the `[sym]` log it uses float buffers of 3.02 + 5.23 GB for its power iteration. This program shares nothing with it but the format, and it is exact.

## Arithmetic (exact, no floating point in certified quantities)
All accumulators are `unsigned __int128`.
- Every partial sum in pass 1 is a sum of V over distinct full tuples. So it is ≤ Σ_full V ≤ a·Σ_stored V, because each full tuple rotates to a stored one, at most a to one.
- The pass-2 bound is a·Σ_stored Y.
- Both bounds are computed with overflow checks and are required to be < 2^127.
- Y is stored in 8, 10 or 16 B per stored tuple, as the pass-1 bound is < 2^64, < 2^80, or neither. Every store is checked.
- Ratios are compared by exact 192-bit cross-multiplication.

No u64 shortcut and no FE_UPWARD fallback is used.

## Build and run
```
gcc -O2 -fopenmp -o helixsym helixsym.c -lm
gcc -O2 -o symtool symtool.c                      # test utilities only
helixsym cert  a B c vec.f32 [--round k] [--K dec]... [--force]
helixsym check a B c vec.f32                       # input checks only (support, sign, orbits, K)
helixsym apply a B c vec.u64 out.u128              # compressed W = M Mᵀ V, for tests
helixsym estimate a B c                            # counts, memory, work per block
```
- `HS_MAXM=m` stops pass 1 after block m. It is for timing runs only, and its output is not a certificate.
- `symtool` modes: `mkrand` (random invariant or non-invariant test vectors), `expand` (compressed → full), `compress`, `symmetrize`, `cmpw` (compares W at every full index).

## (7,6,3): the run for the lead (not started here)
```
cd problems/hard-square-3d/src/exact-helix-sym
gcc -O2 -fopenmp -o helixsym helixsym.c -lm
OMP_NUM_THREADS=4 ./helixsym cert 7 6 3 /home/user/scratch/v76c3.bin [--K <candidate>] \
    > ../../results/helix-symcert76c3-<date>.txt 2> ../../results/helix-symcert76c3-<date>.log
```
**Memory.** This is independent of the thread count:
- v: 1.21 GB
- Y: 3.02 GB. The current file's a·ΣV = 2^64.57 gives the 10-byte class. It would be 2.42 GB at 8 B, or 4.84 GB at 16 B.
- block: 1.37 GB
- tensors: 0.13 GB

That is **≈ 5.8 GB** (at most 7.6 GB if the final vector needs 16-byte Y). Together with `dths` (≈ 10 GB) it exceeds the 15 GB machine, so run it after `dths` has finished.

**Work per pass (`estimate`).**
- 5,019 units;
- 1.22·10^10 reads through `canon()`;
- 2.13·10^11 u128 additions.

That is 21× and 23× the (6,6,3) counts.

**Time [heuristic, extrapolated].**
- (6,6,3), measured with 1 thread: 47–52 s in total.
- Real (7,6,3) vector, pass-1 blocks m ≤ 1, measured with 1 thread: 40.8 s for 2.49·10^9 reads, which is 20 % of the pass-1 reads (≈ 16 ns per read from DRAM).
- Estimate for 1 thread: pass 1 ≈ 7–10 min, pass 2 ≈ 8–12 min, plus about 3 min of input and orbit checks, so **≈ 20–25 min**.
- Estimate for 4 threads: **≈ 8–12 min** (allow 30 min).

Before the real run, run `OMP_NUM_THREADS=4 ./validate.sh BIN SCRATCH small` once (a few minutes). All of my runs were single-threaded, because the lead's job was running.

## Validation (`validate.sh BIN SCRATCH all`; log `validation-2026-12-07.log`)
Small cases (19 of them) **[verified]**:
- The cases: (4,4,1), (5,4,2), (3,6,1), (6,4,1), (3,4,0), (4,4,2), (4,4,−1), (5,4,0), (5,4,4), (4,6,3), (3,8,1), (4,6,0), (5,6,2), (5,6,−1), (4,8,1), (3,10,2), (7,4,3), (7,4,1), (6,4,3).
- `apply`: W at every full index equals helixcert's `apply` on the expanded vector.
- `cert`: four f32 vector kinds (Y storage 8, 10 and 16 bytes all occur) each give the same reduced R, the same certified K and the same min ratio as helixcert.

Sanity checks **[verified]**:
- A non-invariant input is refused. With `--force`, the Y orbit check fails too.
- An invariant (5,4,2) vector read with c = 1 fails the support check.

(6,6,3) **[verified]**:
- A random vector matches exactly.
- The lead's uncompressed float iterate `v66c3.bin` is not exactly rotation-invariant: 398,045 orbit mismatches after compression, from float roundoff. After `symtool symmetrize`, both programs give R = 74108961952069678217/331705472, R^{1/72} = 1.437562185132…, certified K = 1.4375621852. Their argmax states are rotations of each other.
