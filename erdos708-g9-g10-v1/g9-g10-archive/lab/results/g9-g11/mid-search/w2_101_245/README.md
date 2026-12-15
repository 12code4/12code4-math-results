# g(9) middle band, case list lines 101–245, window2 checker

- Input: lines 101–245 of `../undecided_D_rev.txt` (145 sets, copied to `part.txt`), base commit f3030a9.
- Checker: `problems/erdos-708/src/g7f_window2.c`, `gcc -O2`, run as `./g7fw2 12 --part K 4` (K = 0..3). Checker and list unchanged.
- Machine: Claude Code cloud container, 4 cores; started 2026-12-13 23:48 UTC, finished about 2026-12-14 01:03 UTC.
- Result **[verified]** (this checker, these 145 sets): 145 OK, 0 FAIL, 0 CAP. Merged per-line output in `w2_merged_101_245.txt`.
- Checker time: 13,873 s summed over one run per set (14,246 s including duplicates).
- Scheduling: after part 2 finished, the remaining sets of parts 0 and 3 were run in extra single-input processes on the freed cores (`part0_rest.txt`, `part0_case*.txt`, `part3_case*.txt`), and the original part 0 and part 3 processes were stopped once their remaining sets were covered (`.done` files show exit 143). 25 sets were run twice by independent processes; all 25 agree.
- Slowest sets: line 237 (1183 s), 141 (1084 s), 133 (1079 s), 134 (960 s), 123 (866 s).
