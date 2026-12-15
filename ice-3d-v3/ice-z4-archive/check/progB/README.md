# progB — independent checker for the ice-4d layer transfer matrix

Written from the task definition only (no code from `problems/ice-4d/src/` or `/home/user/w/` was read).
Machine for everything below: cloud VM, 4 cores (Intel Xeon @ 2.30 GHz), 15 GB RAM, gcc 13.3, `-O3 -march=native -fopenmp`.

## What it computes

Input: lattice `(a,b,c,d,e,f)` (HNF rows `(a,0,0),(b,c,0),(d,e,f)`, `n = a·c·f`) and a vector file `V` (little-endian uint64, `2^n` entries, all ≥ 1, index `Σ_s a_s 2^(n−1−s)`).
Output: `(TV)(b) = Σ_a T(a,b) V(a)` **exactly** for every `b`, then for every popcount sector `p` the exact maximum of `(TV)(b)/V(b)` over `|b| = p`, the overall maximum, and `(overall max)^(1/n)` rounded up to 10 decimals.

Site numbering, reduction to the box (third row, then second, then first), edges `{x, x+e_i}` and the state index convention follow the task text exactly; `progB` builds the graph itself and rejects loops.

## Method

**Edge-by-edge sweep with per-site counters.** For each site keep `k_s = a_s + (#processed layer edges oriented into s)`. With `r` of its `2d` edges processed, `k_s` can only lie in
`[lo(r), hi(r)] = [max(a_min, d + b_min − (2d − r)), min(a_max + r, d + b_max)]`
(the final in-degree condition is `k_s ∈ {d, d+1}`, `b_s = k_s − d`). The state is a dense mixed-radix array with one digit `k_s − lo(r_s)` per site: an untouched site's digit is `a_s`, a saturated site's digit is `b_s`; only "active" sites (0 < r < 2d) have radix 3–5. Processing edge `{u,v}` maps
`new(k_u, k_v) = old(k_u, k_v − 1) + old(k_u − 1, k_v)` (two orientations), with the new domains. Total work per pass = Σ over the 3n steps of the array size; memory = the largest old+new pair, held in one buffer whose two ends alternate.

* **Edge order** (`plan.py`): greedy + simulated annealing minimising the peak log-size (and total work); when the best split still needs > 2·10^11 element updates, a second annealing stage optimises the edge order directly for the total work of the best split under the memory budget (this cut the planned work for the hard n = 24 lattices from ≈2·10^13 to ≈2.7·10^12 per pass).
* **Kernel:** for fixed values of the untouched axes, the new block over the lower endpoint's digit and the faster axes is contiguous, and each source is a contiguous old row shifted by a constant, so each edge step is a set of contiguous copy/add loops, parallelised with OpenMP over the slower axes.
* **Split runs** (memory/time trade-off): optionally fix the a-bits of a set A of late-touched sites and the b-bits of a set B of early-finished sites; by linearity `TV = Σ_α T V|_{a_A=α}`, and each b-pattern on B is an independent slice of the output. `plan.py` picks A, B so that one run fits the memory budget with the least total work.
* **Exactness:** every pass is arithmetic mod one modulus: 2^64 and 2^63−25, plus 2^61−1 when needed; the exact integer is rebuilt by Garner's algorithm. Range: by Shearer's lemma (each edge lies in exactly two stars, and a star with in-degree in `{d−1+b_s, d+b_s}` has `Q = C(2d,d−1)+C(2d,d)` configurations, Q = 35 for d = 3), `Σ_a T(a,b) ≤ Q^(n/2)`, so `(TV)(b) ≤ maxV · Q^(n/2)`. Two moduli are used when this is < 2^64·(2^63−25) (true for n = 24 with any uint64 V), otherwise three (≈2^188). `finalize.py` re-checks the inequality exactly with big integers.
* **Maxima:** ratios are compared exactly in C by 256-bit cross-multiplication (`X·V(b') vs X'·V(b)`); `finalize.py` reduces the fraction and rounds up (exact integer arithmetic: decimal is the ceiling at 15 significant digits; the n-th root is the least `m/10^10` with `(m/10^10)^n ≥ max`).

## Validation (all run on this VM)

(a)+(b) `test_small.py` → `test_small.log`: 15 tiny sections (6 in 2D, 9 in 3D, n = 4…9, several with double edges), each run 4 ways (no split; A=1,B=2 split with the 3-modulus path forced; A=3; B=3) = **60 runs, all pass**:
* `TV` equals brute force exactly for random V with entries up to 2^64 (results 72–82 bits, so the CRT is exercised). Brute force (`brute.py`) enumerates all 2^(dn) orientations with numpy and builds the graph by an **independent** method (lattice-membership test, not the box reduction).
* per-sector maxima and argmax agree with an exact Python computation;
* `T = T^t`, `T(~a,~b) = T(a,b)` and popcount conservation (`T(a,b) ≠ 0 ⇒ |a| = |b|`) hold for every brute-force T.

`test_mid.py` → `test_mid.log` (n = 12, 16, 20; lattices (4,1,3,0,2,1), (8,1,2,2,1,1), (10,1,2,2,1,1)), exact:
* `⟨u, Tv⟩ = ⟨Tu, v⟩` for random u, v (symmetry), `(T ṽ)(~b) = (Tv)(b)` with `ṽ(a) = v(~a)`;
* two different edge orders, one with a 2+2-bit split, give identical TV;
* `(Tv)(0)/v(0)` is an integer independent of v (= number of Eulerian orientations of the layer graph: 334712, 17131032, 909491672).

(c) `power.py 2 4 0 4` → `power_4x4.log`: 2D 4×4 torus section (rows (4,0),(0,4), layer degree 4), exact-integer power iteration with Collatz–Wielandt brackets (upper: max ratio over all b; lower: min ratio in the dominant sector 8). After 10 iterations both ends give **ρ(T)^(1/16) = 2.5523950803** (rounded up), matching the target.

## Performance and limits

| lattice | n | runs (split) | peak RSS | wall (2 moduli) |
|---|---|---|---|---|
| (10,1,2,2,1,1) | 20 | 1 | 0.93 GB | 2.6 s |
| (11,1,2,2,1,1) | 22 | 1 | 3.7 GB | 12.5 s |
| (8,1,3,0,2,1) | 24 | 2 | 7.6 GB | 58.7 s |
| (13,1,2,2,1,1) | 26 | 8 | 8.7 GB | 257 s |
| (10,7,1,5,0,2) "isotropic" | 20 | 4 | 8.7 GB | 79 s |
| (22,12,1,18,0,1) "isotropic" | 22 | 32 | 8.2 GB | 762 s (first pass shared the CPU with a planner run; second pass 266 s) |

Random test vectors; all at 2 moduli; the n = 22 and n = 24 thin results agree exactly with earlier 3-modulus runs of the same inputs. Speed ≈ 1.4–2·10^9 state elements per second per modulus pass (`process_inbox.py` estimates with 1.5·10^9). Cost depends strongly on the lattice: it grows like 2^n times c^(width of the edge order). The thin lattices (planner peak ≈ 2^(n+6.8)) are cheap. For "isotropic" lattices the best orders found have a peak of about 2^(n+14); e.g. at n = 24, (24,19,1,16,0,1), (3,1,8,0,5,1) and (12,8,1,6,0,2) are planned at 2.7–3.2·10^12 updates per pass with 256 split runs. That is **about 1 hour on this VM (estimated, not run)**. `process_inbox.py` refuses a file whose estimate exceeds 1.2 h and says so in its out file. Planning such a lattice takes 2–8 minutes.
Memory ceiling: V plus 2–3 result arrays take 8·2^n·(1+moduli) bytes, so n = 28 is the most that can fit in about 10 GB, and only for thin lattices; n = 26 was tested, n = 28 was not.

## How to run

```
gcc -O3 -march=native -fopenmp -o progB progB.c -lm
python3 plan.py 3 a b c d e f --out plan.txt [--budget-gb 9] [--split kA kB]
./progB plan.txt V.u64 raw.txt [--dump TV.bin] [--threads 4]
python3 finalize.py raw.txt
python3 process_inbox.py          # one pass over ../inbox, writes out_<name>.txt here
./poll.sh <epoch-deadline>        # repeat every 3 min
python3 test_small.py; python3 test_mid.py 8 1 2 2 1 1; python3 power.py 2 4 0 4
```
`--dump` writes the exact TV as 3 uint64 limbs per b (low first).

## Not checked / caveats

* Brute force covers only n ≤ 9 (2D) and n ≤ 8 (3D). For larger n the evidence is the exact identities in `test_mid.py`, the 2D 4×4 eigenvalue, and agreement between different edge orders/splits. None of this is an independent recomputation of TV at n ≥ 10.
* The edge order is heuristic: a better order may exist, so the stated limits are about this implementation, not the problem.
* The runtime estimate used to skip files (`RATE` in `process_inbox.py`) is a measured constant for this VM.
* The Shearer bound is applied as stated above (a standard argument, written out here, not formally checked); in every run it is checked exactly against the actual maxV.
* `explore.py` and `vorder.py` are scratch tools for choosing orders; they play no part in the results.
