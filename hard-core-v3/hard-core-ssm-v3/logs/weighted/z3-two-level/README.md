# Z³ hard-core SSM via the two-level criterion (Theorem W2), 2026-12-13

Theory: notes/sup-potential-z3.md §5 (Theorem W2, Lemma M, Lemma D2, tangent bound, Lemma C). Fresh AI referee: HOLDS WITH FIXES (gap: monotonicity in λ, now Lemma M); second fresh referee on Lemma M: HOLDS; third fresh referee on the v3 paper sections: HOLDS (cosmetic fixes applied). No human referee.
Machine: cloud container, 4 cores, 15 GB RAM. Branch claude/project-thread-5cwnis. Nothing ran on the owner's PC.

## Main certificate: λ = 1901/2000 = 0.9505, K = 18 (rule B, same automaton as results/z3-sup-2026-12-12)

| step | command | runtime | result |
|---|---|---|---|
| automaton | `KILLR="9 7 1 3 5 4 9 5 7 1 3 0 0" DUMP=/tmp/d18.bin pt_kill3r zd 3 18` | 209 s | 63,450,713 states, 234,160,709 transitions; sha256 a42f9989fb83417d4565aaebcee70e1da66f4c26a48cf30f9e121e3c8ca2b434 |
| float vector | `src/z3push/two/two_eig /tmp/d18.bin 0.9505 25 ... /tmp/z2_18_0.9505.bin` (LEVELS 2, 2 threads; log two_eig_k18_09505.log) | 2,575 s | CW-upper 0.999852735 |
| tables | `python3 src/indep_w/tables.py 1901 2000 ...`, `python3 src/z3push/w2cert/tuv_tables.py 1901 2000 20 ...` | | hashes in sha_k18_9505.txt |
| exact check 1 (w2cert, lead) | `OMP_NUM_THREADS=3 w2cert d18.bin z2_18_0.9505.bin z2_18_0.9505.bin.lmu iw_tab_1901_2000.bin tuv_1901_2000.bin` | 4,323 s, 3 threads | PASS, 63,254,468 condition states, 0 failing; max bound/z_s = 0.999852760156 at state 40224259 (w2cert_k18_1901_2000.log) |
| exact check 2 (w2check, independent, written from the math only) | `W2C_RANGE="lo hi" w2check check d18.bin z2_18_0.9505.bin 1901 2000 z2_18_0.9505.bin.lmu -v`, 4 single-thread processes on [0,15862679), [15862679,31725358), [31725358,47588037), [47588037,63450713) | 2,708 s (longest part) | all 4 PASS; condition states 15,849,710 + 15,833,574 + 15,822,513 + 15,748,671 = 63,254,468; 0 failing; no pattern branching needed; max ratio 0.999852735190 (w2check_k18_1901_2000_part*.log) |

The w2cert run above used the binary built before the referee's hardening (sha in sha_k18_9505.txt as `/tmp/w2cert`); the hardened version (P Q check, PARTIAL verdict, NaN, rowp order) gives identical ratios on K = 12. w2check_r = committed src/indep_w2/w2check.c with the W2C_RANGE option (commit a6c2cb11), built `gcc -O2 -fno-fast-math -ffp-contract=off -o w2check_r w2check.c -lm`; a first single-process run was stopped at about 35% when the cloud machine idled and was replaced by the split run.

z2_18_0.9505.bin sha256 2a838d576799e37b295bf4bc9fb69ba31b4ed716f17701bfffd722694b8238db; .lmu 6bbf8c0689ea9f22a16014bb1e227dd5328f1fe383a0943d7e4883d50de72b23. The dump and vectors (1.7 GB, 0.5 GB) are not stored; rebuild and compare hashes.

## Other two-level certificates
- K = 16, λ = 303/320 = 0.946875: w2cert PASS max 0.999961176564 (838.7 s, 3 threads); w2check PASS max 0.999961175479 (633 s, 1 thread). Logs w2cert_k16_303_320.log, w2check_k16_303_320.log; hashes sha_k16.txt.
- K = 18, λ = 949/1000: w2check PASS max 0.998647042988 (8,844 s). Log w2check_k18_949_1000.log.

## Controls
K = 12 vector at 93/100: both checkers PASS at 0.996935519 / 0.996935507; the same vector at 94/100 FAILS on all 25,835 states; perturbed vectors fail at the same state (13773) in both checkers. w2check range split tested on K = 12: two halves give the same verdict and maximum as one run.

Superseded on Z³ by the three-level certificate at 47707/50000 (results of the three-level thread, JOURNAL Entry 33); the two-level value is kept in the v3 draft as a proposition.
