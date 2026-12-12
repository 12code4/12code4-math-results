#!/bin/sh
# Referee 2 (2026-12-07): reproduce every check of notes/referee-2.md. Run from problems/polycubes.
# Total about 3 min on 4 cores (the brute force dominates; the four lines marked & run in parallel).
cd "$(dirname "$0")"
python3 brute_valid.py 2 12 std split rev rand1 &
python3 brute_valid.py 3 9 std rand2 &
(python3 brute_valid.py 4 7 std split rand3; python3 brute_valid.py 5 6 std rand4) &
(python3 brute_valid.py 6 6 std rand5; python3 brute_valid.py 7 5 std rand6; python3 brute_valid.py 8 5 std rand7) &
wait
for m in later_sibs plus_f ggp; do python3 brute_valid.py 2 7 std --mutant $m; python3 brute_valid.py 3 5 std --mutant $m; done
python3 grammar_count.py 2 40; python3 grammar_count.py 2 20 split; python3 grammar_count.py 2 20 rev
python3 grammar_count.py 3 18; python3 grammar_count.py 3 12 split; python3 grammar_count.py 4 10; python3 grammar_count.py 5 7
python3 certs_check.py ../../results/certs-d2-12.json 5
python3 chain_numeric.py A
DMAX=200000 python3 chain_numeric.py B
D2=3000 python3 chain_numeric.py C
python3 chain_numeric.py D
ARCS=20000 python3 chain_numeric.py E
python3 turn_only.py
