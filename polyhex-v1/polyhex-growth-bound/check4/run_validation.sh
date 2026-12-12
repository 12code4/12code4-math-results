#!/bin/sh
# check4: rebuild and re-validate everything that is light (R=2-sized).
# usage: sh run_validation.sh [WORKDIR]   (WORKDIR defaults to ./work, not committed)
set -e
cd "$(dirname "$0")"
W=${1:-work}; mkdir -p "$W"
gcc -O2 -Wall -o gbuild gbuild.c
gcc -O2 -fopenmp -o gsolve gsolve.c -lm
TMPDIR=$W python3 crosscheck.py                      # C builder == Python reference
./gbuild certs/paper_R2.cfg "$W/paper"                # 28 types, 67 vars, 4848 monomials
./gsolve "$W/paper" crit 5.6 5.8                      # 1/x* = 5.685872501
python3 certify.py "$W/paper" certs/cert_paper_R2_56859_10000_K40.txt 56859/10000 40
./gbuild certs/alt1.cfg "$W/alt1"
python3 certify.py "$W/alt1" certs/cert_alt1_56399_10000_K40.txt 56399/10000 40
# brute force (about 2.5 min each):  python3 bruteforce.py 9 paper|alt1|alt2
./gbuild certs/fwd29.cfg "$W/fwd29"
python3 certify.py "$W/fwd29" certs/cert_fwd29_56334_10000_K40.txt 56334/10000 40
python3 monotone_test.py
# order (1,-1,0,2,-2,3) on fwd29: 1/x* = 5.6316242; 5.6316 is NOT certifiable for this grammar
./gbuild certs/ord1m1_fwd29.cfg "$W/o1"
python3 certify.py "$W/o1" certs/cert_ord1m1_fwd29_563163_100000_K40.txt 563163/100000 40
python3 certify.py "$W/o1" certs/cert_ord1m1_fwd29_56317_10000_K40.txt 56317/10000 40
python3 series_np.py "$W/o1" 14
