# g(9) middle band, lead's lines: hbox on sets lines 33–66, window2 on D line 28

- Base commit a28db4b (merged into this branch; checkers and both lists identical to a28db4b).
- hbox: `gcc -O2 -march=native`, `./hbox 12 --auto --part K 3` (K = 0..2) on lines 33–66 of `../undecided_sets_rev.txt` (34 sets, `part.txt`). SET numbers are 0-based, so SET k = line 33+k of the list.
- window2: `gcc -O2`, `./g7fw2 12` on line 28 of `../undecided_D_rev.txt` (`d_line_28.txt`).
- Machine: Claude Code cloud container, 4 cores; 2026-12-14, started 02:25 UTC, all done within 90 s wall.
- Result **[verified]** (these checkers, these inputs): hbox 34 OK, 0 FAIL, 0 CAP, 234 checker-seconds; window2 line 28 OK (5.1 s).
- Slowest hbox sets: SET 22 = line 55 (39.8 s), SET 21 = line 54 (39.5 s), SET 32 = line 65 (28.7 s).
