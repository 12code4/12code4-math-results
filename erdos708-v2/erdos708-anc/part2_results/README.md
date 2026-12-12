# Run records for Part II

One directory per run in Table "Runs" of Part II. Each holds a README (range, list, program, machines, times), the wall-time logs, the verification output, and SHA-256 hashes of the raw outputs. Raw outputs are not included; the drivers in `../part2_src/` regenerate them from the work lists.

| Directory | What it covers |
|---|---|
| `below_n0/pilot090/run_cloud_pilot`, `run_full` | c = 0.9 below n₀: n ≤ 200, then 201 ≤ n ≤ 774 (`cert.c`) |
| `below_n0/pilot077/run_full` | c = 0.77 below n₀ (`cert.c`) |
| `below_n0/pilot070/run_n15_314` | c = 0.70 below n₀ (`cert.c`) |
| `below_n0/pilot067/run_n15_355` | c = 2/3 below n₀ |
| `below_n0/pilot060/run060y_n15_289`, `run065y_n15_239` | c = 0.6 and 0.65 below n₀ |
| `band055/cert2/run055_n15_517` | the 0.55 band, n = 15–517 (`cert2.c`) |
| `band050/run050L_n201_495`, `band050/small` | the n²/2 strip on gap-smooth sets (`cert2g.c`; n ≤ 200 with `cert2.c`) |
| `bridge/run055_n15_473` | infeasible M of the 0.55 band, n = 15–473 (`cert2.c`) |
| `bridge/run{060,065,067,070,077r,090r}_n15_*` | infeasible M of the bands in [0.6n², n²): 1,257,503 points, 13,570 core-s (`cert2.c`) |
| `thm14/ref17.txt`, `ref17_d3k3.txt`, `ref17_d4_055.txt`; `below23/h17_D3k3.txt` | the two checkers (h17, ref17) of the large-n thresholds D4k3, D3k3 (c = 1/2) and D4 (c = 0.55) |
| `d1l_d2cl_B` | checker B on every n for rows D1L and D2cL at c = 11/20 and 1/2 |
| `second_checks/loc3`, `second_checks/lemma_bb` | third, separately written programs (with their sources) for LOC₃ at c = 1/2 on every n in [163, 5277] and its tail at N = 5277, and for F(W) ≥ 109/25 over 5-antichains |
| `lever050` | thresholds of Lemma OV / row D4P-VVu-S for 400 ≤ n ≤ 596 (checkers A and B), the brute-force check of Lemma OV, and the rebuild of work050L from work050 and the threshold table (sha256 1a82c690…41335756) |
| `referee_s22` | the referee's reruns of the two antichain searches and their small reproductions |
| `s22` | Section on rows D3, D3k3, D4, D4k3 and Lemma BB: thresholds by ref17 and an independent interval evaluator; the 5-antichain search by bbK.py and bb22.py (programs in `part2_src/s22`) |

Labels such as "Entry 289" or "S24" refer to the author's lab notes, which are not public.
