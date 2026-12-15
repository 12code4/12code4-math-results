# Z³ hard-core SSM at λ = 47/50 = 0.94 via the weighted sup-potential criterion (Theorem W)

Date 2026-12-12. Machine: cloud container, 4 cores, 15 GB RAM. Branch claude/project-thread-5cwnis.
Theory: notes/sup-potential-z3.md (Theorem W, Lemma D, §4). Unrefereed until the fresh referee report (JOURNAL Entry 31).

| step | command | runtime | result |
|---|---|---|---|
| automaton | `KILLR="9 7 1 3 5 4 9 5 7 1 3 0 0" DUMP=/tmp/d18.bin pt_kill3r zd 3 18` | 209 s CPU | 63,450,713 states, 234,160,709 transitions (build18.log; same counts as the published K = 18 certificate) |
| float vector | `OMP_NUM_THREADS=3 src/z3push/supcert_eig /tmp/d18.bin 0.94 90 - /tmp/y18_0940.bin` | ~58 min | CW-upper 0.99944403 from iteration 80 on (eig18_0940.log) |
| tables | `python3 src/z3push/supcert_tables.py 47 50 tab_47_50.bin` | 4 s | sha256 32f461d2…df26 |
| exact check 1 (supcert, u128 integers) | `OMP_NUM_THREADS=4 src/z3push/supcert /tmp/d18.bin /tmp/y18_0940.bin /tmp/y18_0940.bin.lmu tab_47_50.bin -R 0.99945` | 80 s | PASS, 63,254,468 states, 0 failing; max μΓ_ub/z_s = 0.999449019 (supcert18.log) |
| exact check 2 (independent, src/indep_w/iwcheck, directed-rounding doubles, own tables) | `iwcheck check /tmp/d18.bin /tmp/y18_0940.bin /tmp/iw_tab_47_50.bin` | 281 s, 1 thread | PASS, 63,254,468 states, 0 failing; max 0.999444030 at state 62039083; also PASS with z = 1e-12 on degree-0 states |

sha256: d18.bin a42f9989fb83417d4565aaebcee70e1da66f4c26a48cf30f9e121e3c8ca2b434; y18_0940.bin f26d4054837ef84c8916e79b4506fceab45463dd3072178f564031b431828715; y18_0940.bin.lmu 2b7220203b6df3731f1e28fc81668ffcc33d076b1bc30d21704cb2a6486e25d2.
The 1.7 GB dump and the 0.5 GB vector are not stored (project storage is full; too large for git). Both are reproducible with the commands above; compare the hashes.

Controls: λ = 47/50 fails at K = 12 (both checkers, all states, ratio 1.00574); the K = 16 vector at λ = 47/50 fails (1.00101); scaling z at the argmax state by 0.999 fails. Brute-force Φ_s from the definition on 200 sampled d18 states plus the argmax state: never above the rigorous bound, gap ≤ 4e-9.
