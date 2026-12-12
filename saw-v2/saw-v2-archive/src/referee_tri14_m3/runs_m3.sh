#!/usr/bin/env bash
# referee runs, 1 thread, niced, <= 600 MB virtual
ulimit -v 600000
B=./btri
X=0x1.f0906d4e8b344p-3
t() { local n=$1; shift; local s=$(date +%s); nice -n 19 "$@" > $n.txt 2>&1; echo "$n rc=$? $(( $(date +%s)-s ))s" >> runs.log; }
t bounds10_t1 $B --threads 1 --bounds 10
t cert10_xc_t1 $B --threads 1 --cert 10 $X
t run10_t1 $B --threads 1 --run 10 --pred 4.1108 --eps 1e-8
t brun10_K0_t1 $B --threads 1 --brun 10 --pred 4.1108 --eps 1e-8 --keep 0
t brun10_K187441_t1 $B --threads 1 --brun 10 --pred 4.1108 --eps 1e-8 --keep 187441
t cert11_xc_t1 $B --threads 1 --cert 11 $X
echo ALLDONE >> runs.log
