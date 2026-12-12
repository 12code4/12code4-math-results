results/m3_4612/referee -- referee re-check of cert_F_core_7079776.json (machine 3, Claude referee), 2026-11-26
Code: src/referee_4612up_m3/{geom.py, ref4612up.py, extra_checks.py, celldp.c, dinic.c}, commit 86ad6f3.
Machine: cloud container, 4 cores / 15.7 GB shared with other jobs; every run 1 thread, ulimit -v 600000, nice -n 19.
python 3.13.18, gcc 13.3 (-O2). Build: gcc -O2 -o bin/celldp celldp.c; gcc -O2 -o bin/dinic dinic.c.
Run (from problems/percolation-pc): REF_BIN=bin REF_TMP=tmp python3 src/referee_4612up_m3/ref4612up.py CERT [--p a/b] [--tests] [--edge-dp] [--nprimes n]
Range of each check: all up-sets of NC(12) (208012 nodes, 1961256 covers); exact laws (18 or 22 primes near 2^61 + CRT,
numerators asserted in [0,D] and summing to D); W = floor(2^58 (P-Q)) exactly; own Dinic; Python-int flow re-check.

file              | what                                                                      | wall
run_pstar.log     | p* = 221243/312500, with DP self-test vs brute force: VERIFIED             | 62 s, python RSS ~300 MB
run_ctrl.log      | control p = 7079775/10^7, same (x, piece): NOT VERIFIED, exact P(U)-Q(U) = -2.67e-7 | 61 s
run_edge.log      | p* again, plus P recomputed with 54 bond cells (mod 3 primes): identical    | 75 s
run_extra.log     | Q by a second decomposition; generator mu by the DP; 197726 explained      | 29 s
run_7089083.log   | cert_F_core_7089083.json (22 primes): VERIFIED                             | 66 s
