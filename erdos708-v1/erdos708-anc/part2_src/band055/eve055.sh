#!/bin/bash
# band055, builder 2026-12-04 evening: the certification steps of notes/band055 s.5, one job at a time, one core,
# nice 19, each job capped at 30 min (timeout 1800; a job that hits the cap is logged rc 124 and must be re-split).
# usage: eve055.sh d4p | d4pBr | d3y | x6c | xv7 | hs4 | all      outputs results/hall_dec3/band055/rows055/, log eve.log
#   d4p    per c': D4P(1/200) checker A sweep, A certified failure at n0-1, B certified failure at n0-1, B pass at n0
#   d4pBr  per c': checker B at every n of [n0, top] (top 633 at 0.55, 517 above), at A's per-piece grid points
#   d3y    D3Y (S40) at the five c': A sweep [100, 526], A + B failure at n0-1, B at every n of [n0, 526]
#   x6c    X6C (S40) at 0.55: A sweep [60, 526], A + B failure at n0-1, B on [n0, 526] (log-uniform, 20000 draws)
#   xv7    XV7 checker B (new6b.py) at 0.55: every n of [187, 517], certified failure at 186
#   hs4    HS4G checkers A and B at the five c', n in [16, 640]
SRC=/path/to/erdos-708/src/hall_dec3
R=/path/to/erdos-708/results/hall_dec3/band055; O=$R/rows055; mkdir -p $O; LOG=$O/eve.log
T200=$R/vvs_q4_d200.txt
job() { local f=$1; shift; local s=$(date +%s); ( cd $JD && timeout 1800 nice -n 19 python3 -B "$@" ) >> $f 2>&1
        echo "$(date -u +%FT%TZ) rc $? $(( $(date +%s) - s )) s :: $*" >> $LOG; }
CS="11/20 14/25 57/100 29/50 59/100"
tag() { echo $1 | tr / _; }
n0of() { grep -o 'last failing n = [0-9]*' $O/D4P200_A_$(tag $1).txt | head -1 | grep -o '[0-9]*$'; }
run_d4p() { JD=$SRC/band055
  for c in $CS; do f=$O/D4P200_A_$(tag $c).txt; : > $f
    if [ $c = 11/20 ]; then job $f d4pf.py 200 $T200 A-sweep $c 450 633; else job $f d4pf.py 200 $T200 A-sweep $c 250 517; fi
    lf=$(n0of $c); [ -z "$lf" ] && continue
    job $f d4pf.py 200 $T200 A-fail $c $lf
    g=$O/D4P200_B_$(tag $c).txt; : > $g
    job $g d4pf.py 200 $T200 B-fail $c $lf
    job $g d4pf.py 200 $T200 B-pass $c $((lf + 1))
  done; }
run_d4pBr() { JD=$SRC/band055
  for c in $CS; do lf=$(n0of $c); [ -z "$lf" ] && continue; n0=$((lf + 1))
    if [ $c = 11/20 ]; then top=633; else top=517; fi
    a=$n0; while [ $a -le $top ]; do b=$((a + 39)); [ $b -gt $top ] && b=$top
      job $O/D4P200_Br_$(tag $c).txt d4pf.py 200 $T200 B-atA-range $c $a $b; a=$((b + 1)); done
  done; }
run_d3y() { JD=$SRC/lower060
  for c in $CS; do f=$O/D3Y_$(tag $c).txt; : > $f
    job $f d3y.py sweep $c 100 526
    lf=$(grep -o 'last failing n = [0-9]*' $f | grep -o '[0-9]*$')
    pt=$(grep 'grid points used' $f | sed 's/.*n-count  //' | tr ',' '\n' | paste - - | sort -t: -k2 -n | tail -1 | grep -o '[0-9/]*' | head -2 | tr '\n' ' ')
    job $f d3y.py fail $c $lf; job $f d3y.py Bfail $c $lf
    job $f d3y.py Bsample $c $((lf + 1)) 526 4000 7 $pt
  done; }
run_x6c() { JD=$SRC/lower060; f=$O/X6C_11_20.txt; : > $f
  job $f x6c.py sweep 11/20 60 526
  lf=$(grep -o 'last failing n = [0-9]*' $f | grep -o '[0-9]*$')
  T=$(grep 'T used' $f | sed 's/.*T used: //' | tr ',' '\n' | sort -t: -k2 -n | tail -1 | cut -d: -f1 | tr -d ' ')
  job $f x6c.py fail 11/20 $lf; job $f x6c.py Bfail 11/20 $lf
  job $f x6c.py Bsample 11/20 300 526 20000 11 $T
  job $f x6c.py Bsample 11/20 $((lf + 1)) 299 20000 12 $T; }
run_xv7() { JD=$SRC/xv6low; f=$O/xv7B_11_20.txt; : > $f
  job $f new6b.py fail 11/20 186
  a=187; while [ $a -le 517 ]; do b=$((a + 54)); [ $b -gt 517 ] && b=517
    job $f new6b.py range 11/20 $a $b 1; a=$((b + 1)); done; }
run_hs4() { JD=$SRC/hs4; f=$O/hs4g_sub.txt; : > $f
  for c in $CS; do job $f.A.$(tag $c) hs4cert.py $c 16 640; tail -2 $f.A.$(tag $c) >> $f
    job $f.B.$(tag $c) hs4cert_b.py $c 16 640; tail -1 $f.B.$(tag $c) >> $f; done; }
case $1 in
  all) for s in d4p d4pBr d3y x6c xv7 hs4; do run_$s; done ;;
  *) for s in "$@"; do run_$s; done ;;
esac
echo "$(date -u +%FT%TZ) EVE055 $* DONE" >> $LOG
