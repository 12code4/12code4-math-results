#!/bin/bash
# half, builder 2026-12-04 evening: certify D4P (k <= n+3) at c = 1/2 with pieces 1/200 and the rho_4 table to s = 7.5
# (checked: vvs_fine_check.py, results/hall_dec3/half/eve/vvs75.txt).  A sweep [550, 848] is in D4P200k3_s75_c050.txt.
# Steps: A and B certified failure at n0-1, B pass at n0, B at every n of [n0, 839] (A's points, B's own search where
# needed; [840, 848] is already certified with the s <= 7 table), then scan3 rows for task 3.  One core, nice 19, <= 30 min.
S=/path/to/erdos-708/src/hall_dec3; O=/path/to/erdos-708/results/hall_dec3/half/eve
LOG=$O/eve3.log; T75=$O/vvs_q4_d200_s75.txt; f=$O/D4P200k3_s75_c050.txt
job() { local f=$1; shift; local s=$(date +%s); ( cd $S/half && timeout 1800 nice -n 19 python3 -B "$@" ) >> $f 2>&1; local rc=$?
        echo "$(date -u +%FT%TZ) rc $rc $(( $(date +%s) - s )) s :: $*" >> $LOG; }
case $1 in
 cert)
  lf=$(grep -o 'last failing n = [0-9]*' $f | head -1 | grep -o '[0-9]*$')
  job $f dqpf.py 200 $T75 A-fail 1/2 $lf; job $f dqpf.py 200 $T75 B-fail 1/2 $lf; job $f dqpf.py 200 $T75 B-pass 1/2 $((lf + 1))
  a=$((lf + 1)); while [ $a -le 839 ]; do b=$((a + 9)); [ $b -gt 839 ] && b=839
    job $f dqpf.py 200 $T75 B-atA-range 1/2 $a $b; a=$((b + 1)); done ;;
esac
echo "$(date -u +%FT%TZ) EVE3B $* DONE" >> $LOG
