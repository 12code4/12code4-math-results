#!/bin/bash
# half, builder 2026-12-04 evening: c = 1/2 corrections and the task-3 scans (one job at a time, one core, nice 19,
# each capped at 30 min).  Outputs results/hall_dec3/half/eve/, log eve3.log there.
# usage: eve3.sh hs2gap | d4p200 | vvs75 | d4p75 | scan | all
#   hs2gap  (H1)/(H2) checkers A and B at c = 1/2 on [1501, 4607] (the gap between the scan and (H2)'s closed form 4608)
#   d4p200  D4P (k <= n+3, (P5)) with pieces 1/200 at c = 1/2: A sweep [600, 848], A + B failure at n0-1, B pass at n0,
#           B at every n of [n0, 848] (uniform draws; the output gives the number of distinct n)
#   vvs75   VVs table q = 4 on the grid 1/200 up to s = 7.5 (vvs_fine.py) and its independent check (N = 90)
#   d4p75   D4P (k <= n+3) at c = 1/2 with the s <= 7.5 table: A sweep [550, 848]
#   scan    scan3.py at c = 0.51 .. 0.54 for D4P1, D4P3 (s <= 7.5 table), D3Y, D3P3, D2P3, X6C (coarse, checker A)
S=/path/to/erdos-708/src/hall_dec3; R=/path/to/erdos-708/results/hall_dec3
O=$R/half/eve; mkdir -p $O; LOG=$O/eve3.log; T200=$R/band055/vvs_q4_d200.txt; T75=$O/vvs_q4_d200_s75.txt
job() { local f=$1; shift; local s=$(date +%s); ( cd $JD && timeout 1800 nice -n 19 python3 -B "$@" ) >> $f 2>&1; local rc=$?
        echo "$(date -u +%FT%TZ) rc $rc $(( $(date +%s) - s )) s :: $*" >> $LOG; }
run_hs2gap() { JD=$S/half; f=$O/hs3g_gap_c050.txt; : > $f
  job $f hs3g.py 1/2 1501 4607; job $f hs3g_b.py 1/2 1501 4607; }
run_d4p200() { JD=$S/half; f=$O/D4P200k3_c050.txt; : > $f
  job $f dqpf.py 200 $T200 A-sweep 1/2 600 848
  lf=$(grep -o 'last failing n = [0-9]*' $f | head -1 | grep -o '[0-9]*$'); [ -z "$lf" ] && return
  job $f dqpf.py 200 $T200 A-fail 1/2 $lf
  job $f dqpf.py 200 $T200 B-fail 1/2 $lf
  job $f dqpf.py 200 $T200 B-pass 1/2 $((lf + 1))
  job $f dqpf.py 200 $T200 B-sample 1/2 $((lf + 1)) 848 3000 5; }
run_vvs75() { JD=$S/band055; f=$O/vvs75.txt; : > $f
  job $f vvs_fine.py 4 200 700 $T75
  job $f vvs_fine_check.py $T75 90; }
run_d4p75() { JD=$S/half; f=$O/D4P200k3_s75_c050.txt; : > $f
  job $f dqpf.py 200 $T75 A-sweep 1/2 550 848; }
run_scan() { JD=$S/half; f=$O/scan3.txt
  for c in 51/100 13/25 53/100 27/50; do
    job $f scan3.py D4P1 $c 300 1200 10
    job $f scan3.py D4P3 $c 300 1200 10 200 $T75
    job $f scan3.py D3Y $c 150 800 5
    job $f scan3.py D3P3 $c 150 800 5
    job $f scan3.py D2P3 $c 100 600 5
    job $f scan3.py X6C $c 60 700 1
  done; }
case $1 in
  all) for s in hs2gap d4p200 vvs75 d4p75 scan; do run_$s; done ;;
  *) for s in "$@"; do run_$s; done ;;
esac
echo "$(date -u +%FT%TZ) EVE3 $* DONE" >> $LOG
