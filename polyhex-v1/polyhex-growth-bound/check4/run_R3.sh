#!/bin/sh
# check4, R = 3 with the order d5,d1,d0,d2,d4,d3 (offsets -1,1,0,2,-2,3).
# About 6 minutes on 4 cores, < 2 GB RAM.  usage: sh run_R3.sh [WORKDIR]
set -e
cd "$(dirname "$0")"
W=${1:-work}; mkdir -p "$W"
gcc -O2 -Wall -o gbuild gbuild.c
gcc -O2 -fopenmp -o gsolve gsolve.c -lm
./gbuild certs/R3_ordm11.cfg "$W/r3"                 # 33432 types, 317952 vars (7 s)
./gsolve "$W/r3" series 12                           # exact root series
./gsolve "$W/r3" fit 5.48548 2e-6                    # 1/x* = 5.4854748 (float, ~4 min)
./gsolve "$W/r3" div 5.48547 3000000                 # plain iteration diverges below 1/x*
# certificate (already in certs/; regenerate with):
#   ./gsolve "$W/r3" certaa 5.4855 5.4854874 certs/cert_R3_10971_2000_hex.txt
python3 certify.py "$W/r3" certs/cert_R3_10971_2000_hex.txt 10971/2000 100     # exact, ~15 s
python3 bruteforce_c.py certs/R3_ordm11.cfg "$W/r3" 9                           # ~4 min
