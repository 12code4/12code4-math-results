# Lemma K5‴ (F(W) ≥ 109/25 for every 5-antichain): separately written branch and bound

## Program
`bb5_second.py` (Python, exact `fractions.Fraction`), written from the statements (chain rule CR, Harris /
Heilbronn–Rohrbach, pair facts P, Lemma BB of the Theorem 12 note), not from `bbK.py`. Differences of design from
the lab's search (as far as the note describes it): own pair order (`top`: (3,4),(2,4),(1,4),(0,4),(2,3),… or `adj`:
adjacent pairs first); the Harris term uses the best j* ∈ U_i (max over choices) instead of the smallest j; exact
known moduli include every pair inside a linked component (processed or not); least solution of x_i ≥ x_j by
multiplicative Bellman–Ford with infeasibility when the x₄-component would need a scalar > 1 or a positive cycle.
Soundness argument is in the docstring.

`bb5_trace.py`: brute-force exact F over all 5-antichains with max ≤ NMAX, and a soundness trace (each antichain
follows its path in the search tree; at every node on it the node must be judged feasible and bound ≤ F(W)).
`k5_threshold.py`: the K5‴ consequence 109M ≥ 25(2n−1)(n+33) at M = ⌈n²/2⌉.

## Results
| run | result | nodes | runtime |
|---|---|---|---|
| B = 14, q = 109/25, order top | **0 unresolved leaves** | 582,982 (443,134 infeasible, 128,417 pruned, 11,431 branched) | 25 s |
| B = 18, q = 109/25, order top | **0 unresolved leaves** | 2,280,466 | 96 s |
| B = 14, q = 109/25, order adj | **0 unresolved leaves** | 1,515,007 | 106 s |
| B = 18, q = 22/5, order top (control) | 4 unresolved leaves, all fully determined antichains with exact F < 22/5: 275/63 (18,24,27,28,30), 193/44, 307/70, 79/18; least 275/63 > 109/25 | 2,915,501 | 143 s |
| B = 10, q = 109/25 (exploratory) | 11 unresolved (bounds ≥ 95/22, all with '*' pairs) | 97,015 | 4 s |

- Trace/brute force (`out_trace_N40_B14.txt`, 347 s): all 219,826 5-antichains of {2..40}: min F = 275/63 at
  (18,24,27,28,30) only; soundness trace at B = 14 on all of them and on 3000 random antichains (entries ≤ 3000):
  0 failures. (A first test with max ≤ 24: min F = 22/5, 0 trace failures.)
- K5‴ threshold at c = 1/2: last failure n = 360, holds for every n ≥ 361 (matches the paper).
- After these runs, the lab's record `bbK5_q109_25_B18.txt` was read for comparison: bbK.py at B = 18 also has 0
  unresolved leaves (1,719,235 nodes); node counts differ, as expected from the different pair order and bound.
