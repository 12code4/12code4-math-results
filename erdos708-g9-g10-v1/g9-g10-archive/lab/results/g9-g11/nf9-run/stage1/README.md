# Stage 1 of g(9), M 539..9,449 (Entry 283)

The tail (Paliy, refereed) closes M ≥ 9,450, so only 539..9,449 is left. Results from before commit f4ae4cf8 that used `-gmax 9` are invalid because of the tuple_le cache bug.

**Run one chunk:** `./run_chunk.sh <chunk> [jobs]`, for example `./run_chunk.sh A00 4`.
- It needs a C compiler, POSIX sh and git; on Windows use WSL or Git Bash.
- It builds the search from `src/g9g11/g9mid_nf9_search_claude.c`.
- It writes `out/<M>.txt`: the line `R M rc secs leaves bin`, then each leftover set as a line `L M a1..a9`.
- It skips any M that already has a file here or on the PC branch (`claude/erdos708-pc-g2`, under `results/g9-g11/nf9-run/pc/<M>.txt`).
- It commits and pushes `out/` when the chunk ends.

**Chunks** are listed in `manifest.txt`.
- Part A: 2,615 M, about 17 core-hours estimated.
- Part B: the 666 two-band M ≥ 3,000, about 190 core-hours estimated, plus hundreds of leftover sets per M. Part B is held.

**Stage 2:** every leftover set gets the exact checker (hbox, MAXM raised to 9,450). That costs about 20 s per set at M ≈ 550.

## Stage 2 runner

`./run_stage2.sh [jobs] [M-list]` checks every leftover set of each `out/<M>.txt` with leaves > 0.
- **Checker:** `src/g9g11/hbox9k_check_claude.c`, which is hbox from commit a28db4b with only MAXM raised to 9,450.
- **Output:** `out2/<M>.txt`, starting with `V M sets ok fail other rc secs`, then one line per set.
- **Skips:** any M with a verdict here, or on the PC branch as `results/g9-g11/nf9-run/pc2/<M>.txt`.
- **When an M is done:** stage 1 rc = 0, and either leaves = 0 or the verdict has ok = sets with rc = 0.
- **Timing:** M with ~150 leftover sets take about an hour on one core.

## Stage 1.5: Lemma P certificates (Entry 284)
`./run_stage15.sh [JOBS]` runs `pairpack_cert_claude.c` on the leftover sets of every clean `out/<M>.txt` and re-checks each
certificate with `verify_pairpack_claude.py`; results go to `out15/<M>.txt` ("P M sets= ok= no= verified=yes ..."). When
`out15/<M>.txt` exists, stage 2 (`s2_one.sh`) checks only the sets with a NO line (its verdict line says `src=out15-NO`).
Lemma P passed a fresh referee (Entry 284-R, fixes R1–R4). Hardening from that review: pairpack reads the whole
`L M ...` lines (a line whose max is not M becomes ERR and the M goes to `.bad`), and the verifier runs with `--leaves`, so
every certified set is matched to a leaf by content and the uncertified leaves must equal the NO sets (`leafmatch=yes`).
Files made before that: `./reverify15.sh` (run automatically by `run_stage15.sh`) re-checks them and rewrites the header
with `reverified=284R`, or moves them to `.bad`. Stage 2 uses out15 only when its header says `leafmatch=yes` or
`reverified=284R`. g(9) <= 12 on an M then needs: stage 1 clean, and every leftover either certified in out15 or OK in
out2. Smoke test M = 551: 36 leftovers, 21 certified, 15 checked exact, all OK.
Flag: `S2_ALL=1 ./run_stage2.sh` ignores out15 and checks every leftover set exactly (use it if the Lemma P referee fails).
Note: an out2 verdict written with src=out15-NO covers only the uncertified sets; if Lemma P fails review, delete those
out2 files (they say src=out15-NO) and rerun with S2_ALL=1.

## Stage 1.6: Lemma C certificates (Entry 286; refereed in Entry 286-R: PASS with fixes C1–C5)
`./run_stage16.sh [JOBS]` runs `src/g9g11/coinc_cert_claude.c` (built here as `coinc_cert`) on the NO sets of every checked
`out15/<M>.txt` (header `leafmatch=yes` or `reverified=284R`) and writes `out16/<M>.txt` ("C M refereed=286R sets= ok= no=
err= rc= content= badM= lcv= secs=", then one OK/NO line per set). Referee checks inside the runner: the OK/NO lines must be
the input sets by content, all with M=<M>, and every OK set is re-run through the referee's independent verifier `lcv`
(`src/g9g11/referee-coinc/lcv`, Rust, built with `cargo build --release --offline`, no crates), which must also say OK with
the same value. Any failed check gives `out16/<M>.bad`. Stage 2 uses `out16/<M>.txt` only when its header says `lcv=yes`
(verdict line `src=out16-NO`); otherwise it falls back to out15. If `hard_sets.txt` (stage 2 timeouts, lines `M a1..a9` or
`HARD M set: a1..a9`) is present, the runner also certifies those: results in `out16/hard_sets.txt`, the sets still open in
`out16/hard_left.txt`; only those need hbox9k without a time cap. Memory: about 0.8 GB per job, plus up to ~1 GB for lcv.
Speed: about 2–5 s per set for each program (hbox9k: 5 to over 27 min on the same sets). `S16_NOCOMMIT=1` skips the commit.
`S2_NO16=1 ./run_stage2.sh` ignores out16.
Files made before the referee fixes (header `PROVISIONAL(Lemma C unrefereed)`) are handled first by `reverify16.sh`, which
the runner calls: it checks them against out15 by content and runs every OK set through lcv; a file that passes gets
`refereed=286R … lcv=yes reverified=286R`, a file that fails becomes `out16/<M>.bad` (and an `out2/<M>.txt` built on it,
`src=out16-NO`, becomes `out2/<M>.bad`, so stage 2 redoes that M from out15). `out16/hard_sets.txt` is redone on every run.
