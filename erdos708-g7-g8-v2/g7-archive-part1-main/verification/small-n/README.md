# Appendix A (version 2): our own proofs of g(1), ..., g(6) — computations

Run on 28 November 2026 in a 4-core cloud container (Python 3.13, gcc), total well under one core-hour.
The October 2026 proofs, scripts and cloud outputs for n ≤ 6 are in `lab/notes/`, `lab/src/` and
`lab/results/` (lab commit a091453); this folder holds this round's re-runs and the new checks.

| item | what | command | output |
|---|---|---|---|
| C-A1 | the triple lemma at (1,3) (Appendix A.2) for all triples in (M/2, M] containing M, 3 ≤ M ≤ 200 | `src/run_small.sh` | `results/c_a1_tri13.txt` (323,400 triples, 0 failures) |
| C-A2 | n = 4: October certificate checks re-run | `src/october_rerun.sh` (lane n4) | `results/october-rerun-2026-11-28/n4.txt` |
| C-A3 | n = 5: October checks re-run (upper, branches, R5′) | `src/october_rerun.sh` | `results/october-rerun-2026-11-28/{n5upper,n5branches,r5prime}.txt` |
| C-A4 | n = 6: GS(M;6) two ways for M ≤ 400; the 21 sets A ⊆ GS(M;6) with max A = M; exact max h = 6 for each; October n6_peel commands | `src/gs_cross.py`, `src/g6_sets.py`, `../exact` batch solver, `src/october_rerun.sh` (lane n6) | `results/c_a4_gs_cross.txt`, `results/lines.txt`, `results/summary.txt`, `results/batch_T9.txt`, `results/batch_exact.txt`, `results/october-rerun-2026-11-28/n6.txt` |
| C-A5 | lower-bound windows by exact DP; max over windows by branch and bound | `src/lw.py`, `../exact/src/hdp.py`, `../exact` hmax | `results/c_a5_windows.txt`, `results/tri.txt`, `results/k23.txt` |
| C-A6 | independent exhaustive solver (`../exact/src/task2.c`) over all n-sets | `task2 3 60 3 4`, `task2 5 150 4 6`, `task2 6 40 5 7 6`, `task2 41 150 5 7 6` (the last two stopped by timeout; ranges reached are in the files) | `results/t2_n3.txt`, `results/t2_n4.txt`, `results/t2_n5.txt`, `results/t2_n5b.txt` |

The October outputs in `results/october-rerun-2026-11-28/` match the October cloud records
(`lab/results/n4_certify_cloud.txt`, `n5_upper_cloud.txt`, `n5_branches_cloud.txt`, `r5prime_cloud.txt`)
in every count; only timings differ. The two `--g344` runs of `n6_peel.py` were stopped on purpose:
they check a lemma of the October n = 6 route that the version 2 argument does not use.
