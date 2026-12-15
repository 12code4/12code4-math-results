# g(9) middle band, set list lines 101–245, hbox second checker

- Input: lines 101–245 of `../undecided_sets_rev.txt` (145 sets, copied to `part.txt`; SET k = line k+1 of part.txt = line 101+k of the list). Base commit a28db4b (merged into this branch; checker and list identical to a28db4b).
- Checker: `problems/erdos-708/src/g9g11/hbox_check_claude.c`, `gcc -O2 -march=native`, run as `./hbox 12 --auto --part K 4` (K = 0..3). Checker and list unchanged.
- Machine: Claude Code cloud container, 4 cores; started 2026-12-14 01:57 UTC, finished 02:19 UTC.
- Result **[verified]** (this checker, these 145 sets): 145 OK, 0 FAIL, 0 CAP. Merged output with global SET numbers: `hbox_merged_101_245.txt`.
- Checker time: 3,504 s summed over one run per set (3,709 s including duplicates).
- Scheduling: when parts 0 and 1 finished, the not-yet-started sets of parts 2 and 3 (after SET 78 and SET 51) were run in two extra processes on the freed cores (`p2_rest_from82.txt`, `p3_rest_from55.txt`; their `.out` files number sets locally, the merge maps them back). The original part 3 process was stopped after SET 51 finished (exit 143). 17 sets ran twice in separate processes; all agree.
- Slowest sets: SET 51 = line 152 (1,295 s), SET 50 = line 151 (250 s), SET 78 = line 179 (118 s), SET 111 = line 212 (115 s), SET 68 = line 169 (97 s).
