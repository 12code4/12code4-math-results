# Independent exact solver: report (28 Nov 2026)

Written by a Claude agent that did not read or run any lab `src/` code or the referee notes. Saved verbatim in substance by the coordinating session, because the agent could not write report files.

Machine: 4-core cloud container (Xeon @ 2.10 GHz, 15 GB), gcc 13.3 -O2, Python 3.13, pulp 2.9.0 (CBC); every job under `nice -n 19`. About 1.75 core-hours in total, no job over 45 min.

## Verdicts

| Task | Verdict |
|---|---|
| 1. G1 = {851,943,1073,1147,1189,1271,41} | **Confirmed.** h = 9 on an explicit window (certified 9-cover; no 8-cover by DP, ILP and the C solver). Max over all windows is exactly 9 [verified, exhaustive]. |
| 1b. Hu's witness {34,221,289,299,323,391,437}, x = 96360 | **Agree.** h = 9 on [96361, 96797]; max over all windows exactly 9. |
| 2. Small-M exhaustive | **max h ≤ 8 for every 7-set with 10 ≤ M ≤ 50** [verified, exhaustive]. Exact maxima for M ≤ 30 (8 at M = 15, 18–24, 28–30; 7 otherwise); for 31 ≤ M ≤ 50 only "≤ 8" was decided. Says nothing about 51 ≤ M ≤ 124. |
| 3. Structured counterexample hunt at large M | **Not done.** Only 2 of 400 structured sets were attempted (M = 8509, 80194); both hit the node limit. No evidence either way. |
| 4. Lemma GX | **Confirmed.** GS(M;9) recomputed from the definition for M ≤ 2000: nonempty only up to M = 489; 6072 8-sets, matching the lab. **All 6072 have h ≤ 11 on every window** (T = 12: NO for every set, none undecided) [verified]. Exact maxima known for 4287/6072 sets: 4 reach exactly 9, the rest ≤ 8, none reach 10. |
| g(8) ≥ 11 witnesses | **Both confirmed.** {37,41,43,47}×{59,61} (M = 2867) and {41,43,47,53}×{59,61} (M = 3233): each has a window with h = 11 exactly (11-cover; no 10-cover by DP and ILP), and the max over all windows is exactly 11. |

## Method (`src/hsolve.h`, drivers `hmax.c`, `batch.c`, `task2.c`)

Decides exactly "is there a window with h ≥ T", over all x. Reductions, each [proved]:

- **R1 (capping, CRT).** P | ∏B iff Σ_b min(v_p(b), e_p) ≥ e_p for all p; min(v_p(x+i), e_p) depends only on x mod p^{e_p}; by CRT the per-prime residues are independent and all realised. So h depends only on (P, M), and the max over windows is the max over independent per-prime residues.
- **R2 (minimal patterns).** h is non-increasing when a capped valuation increases, so only pointwise-minimal per-prime valuation patterns on positions 1..M are needed. With L the largest j such that p^j ≤ M: enumerate r mod p^{min(e,L)}; if e > L, the window has c multiples of p^L, at most one divisible by p^{L+1}; if c ≤ p−1 that one can be avoided, if c = p all p placements are enumerated (value L+1, realisable mod p^{L+2}).
- **R3 (branch and bound over primes).** With primes in S assigned, h ≤ h_S + Σ_{q∉S} cmax_q (single-prime cover, greedy optimal); prune when the bound is ≤ T−1.
- **R4 (reflection).** x ↦ −x−M−1 maps position i to M+1−i for all primes at once and preserves h.
- **Exact cover at a node.** Positions hit by ≥ 2 assigned primes by include/exclude DFS; single-prime positions filled greedily per prime (disjoint across primes).
- **Task 2 extras.** Dedup by P; dominance (replace a by an unused multiple ka ≤ M, which only increases P); an SDR bound (h ≤ 7 when sorted ⌊M/a⌋ dominate 1..7); skip when Σ cmax ≤ T−1.

Independent checks: `test_bruteforce.py` (720 random sets with M ≤ 30, exhaustive over x by Python DP using only R1: 0 mismatches, also after adding R4); `hdp.py` (exact DP on the real integers); `ilpcheck.py` (ILP in CBC, including infeasibility of |B| ≤ h−1); `witness.py` (rebuilds x from patterns by lifting and CRT, then re-verifies on the integers).

## Witness data

- G1: P = 23²·29²·31²·37³·41⁴, M = 1271, x = 139357960433821186, B = x + {5, 12, 18, 27, 41, 64, 82, 123, 656} (x+656 is the hub). T = 10: NO (131,692 nodes).
- Hu: B = {96369, 96373, 96393, 96407, 96425, 96439, 96441, 96526, 96577}.
- {37,41,43,47}×{59,61}: x = 101271939303078680528627, B = x + {4, 15, 24, 25, 41, 59, 76, 118, 137, 177, 1357}; T = 11 YES, T = 12 NO.
- {41,43,47,53}×{59,61}: x = 459808605192524316459805, B = x + {11, 13, 18, 40, 44, 59, 72, 118, 133, 177, 1475}; T = 12 NO.
- These x are larger than needed (CRT mod p^{min(e, L+2)}); any x with the same residues works.

## Caveats

- Positive results (h = 9, h = 11) are certified on explicit integers by DP and ILP, independently of the C solver.
- Negative results (no window with h ≥ T) rest on the C solver alone, i.e. on R1–R4 above plus the brute-force cross-check at small M. This covers T = 10 for G1, T = 12 for GX and both 8-sets, and all of Task 2.
- Task 3 was essentially not done; Task 2 covers only M ≤ 50.
- `results/gx/rem*`, `out_rem_0*.txt` are the slices of the interrupted exact-value runs, kept for traceability.
