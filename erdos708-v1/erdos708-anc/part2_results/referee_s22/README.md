# Referee reruns for the appendix on rows D3, D3k3, D4, D4k3 and Lemma BB (2026-12-06)

- `bb22_5.txt`, `bbK_5.txt`: bb22.py and bbK.py at (K,B,q0) = (5,18,109/25): identical counts (1,719,235 nodes, 728,439 pruned, 964,834 infeasible), no unresolved leaf.
- `bb_small.txt`: bb22.py at (4,18,71/20) and (5,12,22/5), matching the recorded counts of bb4.py and bbK.py.
- `D2k3_half_q2row.txt`: the row with (q, e_x) = (2,3) at c = 1/2 evaluated without the test b* >= 1/2: pass at n0 = 39,361 and failure at n0 - 1 on 2255 grid points. Not used in this version of the paper.
