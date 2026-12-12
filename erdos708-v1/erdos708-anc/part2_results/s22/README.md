# Appendix (rows D3, D3k3, D4, D4k3; branch and bound for 5-antichains) — runs of 2026-12-06

Programs in `part2_src/s22/` (written from the text of the paper's appendix on these rows,
not from h17.py / ref17.py / bbK.py, except `ref17k3.py`, which imports ref17.py unchanged).
Machine: cloud container (Linux), Python 3, exact `fractions` / mpmath 50 digits.

- `ref17_agent22.txt`: ref17.py rerun on every row of Table r22:tab (D3k3 through ref17k3.py): pass at n0, certified failure at n0-1 on the whole grid.
- `indep22.txt`: indep22.py (mpmath interval, 50 digits): pass at (n0,T,lam) and not certified at n0-1 for every row; extra rows (D3 at c=1/2 with e_x=1, D4 at 1/2, D4k3 at 0.55) for comparison; q=2, e_x=3 at c=1/2 not certified (Remark r22:rem:q2).
- `bbK5_109_25_B18.txt`: bbK.py at (K,B,q0)=(5,18,109/25): 1,719,235 nodes, 728,439 pruned, 964,834 infeasible, no unresolved leaf (~2.3 min).
- `bb22_K5_109_25_B18.txt`: bb22.py, same counts (~2.5 min).
- `k5brute.txt`: exhaustive search over 5-antichains with max <= 40 and <= 64: min F = 275/63 at (18,24,27,28,30).
- `bb22_small.txt`: bb22.py reproduces the recorded counts of bb4.py at (K,B,q0) = (4,18,71/20) and of bbK.py at (5,12,22/5) (referee rerun).
