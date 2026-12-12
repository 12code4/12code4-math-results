# Part A K-line recheck, 99 ≤ M ≤ 124 (g(7) = 9 preprint, DOI 10.5281/zenodo.24624845)

**Verdict.** Every K line that the Part A certificate uses for 99 ≤ M ≤ 124 (44,522 lines,
window lengths M0 = 52..124) was re-decided by the second, independent checker, with no
sampling. All 44,522 agree with the original run (OK), 0 disagree, 0 left undecided.
This includes the 8 lines that timed out in the machine-2 recheck behind the v1.0 preprint.
Tag: **[verified]**: exhaustive branch and bound, finite range above. This is not a formal proof.

## What a K line claims
`K id M0 T p e ...` claims max over all windows of M0 consecutive integers of
h(∏ p^e) ≤ T. The original run (g7f_window2, lab commit a091453) emits a K line only
as a proved bound, so each line's original decision is OK. "Agree" means
refg7m_exact_m2_claude independently returns OK on the same (M0, T, p^e).

## Selection
`src/list_used_klines.py` collects every K id named by an F/G line at M in [99,124] in
results/refg7m_cheap_m2_claude/{cmpB,prod0,prod1} and results/refg7m_close119_m2_claude/{parta,b,c}
(seeds: strip/main, front2/prod). Output: `results/list/used_ids.txt.gz` (44,522 distinct ids)
and `results/list/todo.cert.txt.gz` (their K lines).
`src/merge_partA.py` checks that the id list matches the certificate on M0, T and the core,
and that every checker output line names the same M0, T and exponents.

## Runs (cloud container, Intel Xeon 2.30 GHz, 4 cores, 15 GB, gcc 13.3.0 -O2, Python 3.13.18, nice 19)
- Pass 1, 2026-11-29 06:29–12:00 UTC, 4 shards (seed 20261129 split, per-shard seeds 100..103):
  `src/run_shard.sh S 600 results/pass1`, with a 600 s line timeout and node cap 1e12.
  Result: 44,511 OK, 0 FAIL, 11 timeouts. Checker time over the decided lines: 19.0 h.
- Pass 2, 2026-11-29 12:02–14:15 UTC, on those 11 lines: `src/run_pass2.sh G`, with no
  line timeout and node cap 1e15 (never reached). Result: 11 OK, 0 FAIL.
  Checker time 6.15 h, longest line 5,563 s (6005722).
  At 13:59 UTC the last unstarted line (6005243) was moved from group 1 to its own group 4
  so the two remaining lines could run in parallel; `g1.ids.initial` is the original group-1 list.
- Merge and compare: `python3 src/merge_partA.py > results/compare.txt` (exit 0, "VERDICT: ALL AGREE").

## Lines that needed pass 2 (no time limit)
| id | M0 | T | nodes | time |
|---|---|---|---|---|
| 2009090 | 120 | 9 | 27,606,064 | 953 s |
| 6005243 | 121 | 9 | 12,163,582 | 946 s |
| 6005316 | 121 | 9 | 21,750,428 | 1,401 s |
| 6005337 | 121 | 9 | 9,662,825 | 675 s |
| 6005717 | 121 | 9 | 6,618,540 | 1,017 s |
| 6005722 | 121 | 9 | 31,596,790 | 5,563 s |
| 6005736 | 121 | 9 | 85,244,017 | 2,634 s |
| 2010610 | 124 | 8 | 11,666,724 | 1,939 s |
| 2010615 | 124 | 8 | 29,576,923 | 2,960 s |
| 2010673 | 124 | 8 | 29,576,925 | 3,024 s |
| 2010687 | 124 | 8 | 33,061,906 | 1,042 s |

## The 8 lines that timed out on machine 2 (v1.0 weak point)
| id | M0 | decision | nodes | time | pass |
|---|---|---|---|---|---|
| 2003887 | 108 | OK | 4,471,827 | 299 s | 1 |
| 1017193 | 119 | OK | 17,918,787 | 452 s | 1 |
| 1017281 | 119 | OK | 7,814,511 | 309 s | 1 |
| 6004665 | 121 | OK | 6,382,787 | 294 s | 1 |
| 6004805 | 121 | OK | 5,925,953 | 313 s | 1 |
| 6005552 | 121 | OK | 5,630,833 | 587 s | 1 |
| 2010610 | 124 | OK | 11,666,724 | 1,939 s | 2 |
| 6005717 | 121 | OK | 6,618,540 | 1,017 s | 2 |

The per-M0 table is in `results/compare.txt`.

## Limits
- Both checkers were written by Claude agents, and the selection script by this thread. No human has checked either.
- This rechecks the K lines only, i.e. the window bounds. The F/G frontier logic that combines
  them was re-run and refereed earlier (see the preprint). It was not re-implemented here.

## Checksums (sha256)
```
6195433cdf7ba82fb5afe77129a1b9440c19fef813246ef3fcb5579562bd1e07  lab/src/refg7m_exact_m2_claude.c
b37e6c9ca7e8c4a10a73dee9f9145bb4211bc6233ca51f310de3d5c0213820da  lab/src/refg7m_redecide_m2_claude.py
eeec5eca75bba1ce3ffe920304478c7dc705934aa7ca480671c9b091567425ff  src/merge_partA.py
842285711d7919d273e7c29edc4b250812cca1aefc9761bddbc550ff2b954644  src/list_used_klines.py
53b00fe47561daeafc80d2109b45643eac9eda66d463422ef212ad2a5f4b84c3  src/run_shard.sh
ac06575f31e4a62a448a0f5f2ad1ff0e38ab8172587d424e7dd49e16a26790e6  src/run_pass2.sh
97af315c29e2bb3d3eed290e6ebdc7511c4920b80ce7d048ba7c6af9e0e9c805  results/list/todo.cert.txt.gz
5fd89d5a909ca726c0146aa139dfbff466be33c2e302623d96590750e1615059  results/list/used_ids.txt.gz
c3ee942426b58a2ba2f4e877d39863e4cf93cde181d0b8237f901062ae4398c4  results/compare.txt
```
lab/ is `git archive a091453` of problems/erdos-708 (src, notes, results). The checker binary was built with
`gcc -O2 -o bin/refg7m_exact lab/src/refg7m_exact_m2_claude.c`.
