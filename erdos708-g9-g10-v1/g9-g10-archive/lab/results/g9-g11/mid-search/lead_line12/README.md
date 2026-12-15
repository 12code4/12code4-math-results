# g(9) middle band, hbox on sets line 12

- Input: line 12 of `../undecided_sets_rev.txt` (`line12.txt`: 341 391 403 418 437 442 494 506 527). Base commit a28db4b (checker and list identical).
- Checker: `hbox_check_claude.c`, `gcc -O2 -march=native`, `./hbox 12 --auto`, one core, Claude Code cloud container, 2026-12-14 02:35 UTC.
- Result **[verified]** (this checker, this set): OK, 9,153,964 nodes, 290 s checker time (294 s wall).
