# LOC₃ at c = 1/2: separately written implementation

## Statement checked
Prop LOC_{D*} with D* = 3 (below23-plan §2.3; paper rowsG3 §r3:LOCK5): for n and M = ⌈n²/2⌉
- (a) dbound(M, k) ≤ k − n − 1 for every k ∈ [n+4, 2n], and
- (b) dbound(M, n+3) ≤ 3,

with dbound(M,k) = 1 + N̂₁ + N̂₂(N̂₂+1)/2, N̂ᵢ capacity sums (Lemma CB, CS or BF, level k − 1) over integer
partitions of (⌊2M/(k+2)⌋, k−1] and (⌊2M/(k+2)⌋, ⌈(k+2)/2⌉−1]. Monotone in M (Lemma CB holds for any truncation
t ≤ min⌊M/v⌋), so M = ⌈n²/2⌉ covers every M ≥ n²/2.

## Program
`loc3_second.c` (C, exact `__int128` integer arithmetic with an overflow guard; CS/BF compared after clearing
denominators). Method (own design): per n, no n-blocks; partition by a greedy "widest bin per unit capacity"
(binary search on the bin's lower end; capacity is monotone in the bin), and if that fails, the **exact optimal
integer partition** by DP over all integer bins. Mode `noblock=1`: every k separately. Mode `noblock=0`: k-blocks
[k₁,k₂] inside one n, passing if dbound(M,k₂) ≤ k₁ − n − 1 (valid: the intervals at k₂ contain those at k ≤ k₂ and the
level k₂−1 ≥ k−1); a failing block is redone per k with the exact DP.
Test: `loc3_pyref.py` (Python Fractions, literal CS/BF formulas, brute O(L²) DP without monotonicity shortcuts)
agrees with the C program's greedy ≥ exact and exact values on every k of n = 30, 41, 57, 80, 120 (c = 1/2),
n = 63 (c = 11/20), and every 5th / 7th k at n = 158 / 163: 0 mismatches (`out_pyref_crosscheck.txt`).
Scripts: `run_all.sh` (runs A, B, C1; its C2 stage was replaced by `run_C2.sh`, which splits [3701, 5277] in two).

Tail: `loc3_tail_second.py` (exact rationals, sympy for the quadratics), conditions (T1), (T2), (R2_b), (R1a),
(R1b) of Proposition r3:LOC3tail at N = 5277, (r, K) = (113/100, 17).

## Results (c = 1/2)
| run | range | mode | result | runtime |
|---|---|---|---|---|
| run_A | n ∈ [140, 1500] | every k separately | all n ∈ [159, 1500] pass; failures only at n = 140–150, 152, 158 | 390 s |
| run_B | n ∈ [1501, 20000] | per n, k-blocks | no failure | 86 s |
| run_C1 | n ∈ [1501, 3700] | every k separately | no failure | 1896 s |
| run_C2a | n ∈ [3701, 4600] | every k separately | no failure | 1238 s |
| run_C2b | n ∈ [4601, 5277] | every k separately | no failure | 1162 s |
| tail | N = 5277 | exact | all conditions hold; B₁ = 12, B₂ = 6, H = 193, max D_b = 4849 reproduced | 37 s |

- (b) dbound(M, n+3) ≤ 3 at every n ≥ 140 checked (= 3 wherever printed, runs A and B); in runs A and B the least slack in (a) is 0, at k = n + 4 (dbound 3, need 3).
- The lab's per-n scan (locD_scan.py, its own partition) has last failure 162; this program, with the optimal
  partition, has last failure 158. Both give LOC₃ for every n ≥ 163 (the paper's claim).
- Tail: least N from which each condition holds (scan of N ≤ 5277): T2 3003, R2_1…R2_6 802 / 1439 / 2295 / 3258 /
  4265 / 5277, R1b(K′=3) 1768, R1b(K′=192) 725, T1 and R1a hold already at 500. So N_t = 5277 is exactly the least N
  for these constants (R2_6 binds). The tail proof was also read line by line (regions 1 and 2, the monotonicity
  of each condition in n): no gap found.
