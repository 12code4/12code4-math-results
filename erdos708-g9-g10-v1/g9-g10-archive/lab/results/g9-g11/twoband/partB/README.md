# Part B run: two-band M, 3,000 ≤ M ≤ 9,449 (Entry 284-B, 2026-12-14)

- **Range:** the 666 values of M in chunks B00–B57 of `results/g9-g11/nf9-run/stage1/manifest.txt` (M with two band primes, 3,002 ≤ M ≤ 9,447).
- **Method, per M:** `g9mid_nf9_search_claude.c M M -nf9` (default leaf certificate, gmax 4; source with fixes f4ae4cf8 and 2ee0486), then `askgame_claude.cpp` with T = 12 and node limit 2·10⁷ on every leftover set (`L` line). Driver: `src/g9g11/twoband/run_partB.sh`.
- **Result:** 666 of 666 M finished with search rc = 0 and game rc = 0; 563,142 leftover sets in all (0 at 246 M, median 236, largest 9,375); **563,142 OK, 0 NO, 0 TIMEOUT** (largest game tree 67,804 nodes).
- **Files:** `<M>.txt` = the `R` line (search seconds, number of leftovers, first 16 hex digits of the SHA-256 of the `L` lines, game counts); `SUMMARY.txt` = all `R` lines; `sets/<M>.txt.xz` = the game's verdict line for every leftover set.
- **Runtime:** 54,749 s search + 16,927 s game = 19.9 core-hours; about 4.5 h on the 4-core cloud container.
- **Machine:** Claude Code cloud container, 4 cores, 15 GB. No PC, no GitHub Actions.
- **Code commit:** game and driver as first committed on branch `claude/lucid-hopper-rzis2g` (askgame_claude.cpp unchanged since); search source as merged from `claude/project-thread-l2ifwo` at 2431139.
- **Cross-check:** 240 sets drawn from `sets/` re-decided by the Python program `askgame_claude.py`: all OK, same node counts.
- **Caveat:** the driver recorded the search's exit code (0 everywhere) but did not keep its final `S` statistics line.
