# Z⁴ two-level interval certificate [139/250, 559/1000], rerun 2026-12-13 (10:25–13:15 UTC)

Cloud container, 4 cores, 15 GB. An earlier run lost its lead check at 87% and its scratch files; this rerun rebuilds everything and checks a new vector with both programs.

| step | command | result |
|---|---|---|
| automaton | `KILLRD="9 0 1 6 2 3 4 5  9 0 1 5 6 2 3 4 0" DUMP=z4k16.bin pk3d zd 4 16` (`code/production/pt_kill3d.c`) | 57,807,058 states, 320,132,342 transitions, 291 s; sha256 b8b77ac0… |
| tables | `python3 code/weighted/z3-one-level/tables.py 559 1000 tab_559_1000.bin`; `python3 tuv_tables_zd.py 559 1000 14 tuv_559_1000_i.bin 7 139 250` | N 50929 (as in the referee's header check) |
| vector | `LEVELS=2 LAMLO=0.556 STOPBELOW=0.99995 OMP_NUM_THREADS=4 two_eig_zd z4k16.bin 0.559 30 - z4_cert` | 11 iterations from the constant vector, float CW 0.999941910, 1,083 s (`zgen_z4_rerun.log`) |
| check 1 (lead) | `W2Z_RANGE="lo hi" OMP_NUM_THREADS=2/4 w2cert_zd z4k16.bin z4_cert z4_cert.lmu tab_559_1000.bin tuv_559_1000_i.bin 559 1000`, 8 consecutive ranges | all 8 RANGE-PASS; ranges contiguous over [0, 57,807,058); 57,806,305 condition states; 0 failing; max 0.999941911434 at state 49673633; 8,403 s summed wall (`merge_lead.txt`) |
| check 2 (independent) | `W2SHARD=i/4 w2check_zd check z4k16.bin z4_cert 559 1000 z4_cert.lmu -lo 139 250 -v`, i = 0..3, one core each | all 4 PASS; 57,806,305 condition states; 0 failing; max 0.999941910410 at state 49673633; 3,082–3,708 s per shard |

The 752 degree-0 states (z = 0) are not condition states, as Theorem W2-I allows. `W2Z_RANGE` only restricts the loop over states; a range's PASS is a certificate only together with ranges covering all states, which `merge_lead.txt` checks.

Hashes: `sha_vec.txt` (vector, log μ, automaton, tables, binaries). The vector (460 MB) is not stored; rebuild with the command above and compare.
