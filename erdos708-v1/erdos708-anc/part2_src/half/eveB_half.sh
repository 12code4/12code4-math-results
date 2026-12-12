#!/bin/bash
# half, builder 2026-12-04 evening: the checker-B commands of notes/half s.10 (items 2 and 3) at c = 1/2, one job at a
# time, one core, nice 19, each job capped at 30 min (timeout 1800; rc 124 in the log = hit the cap).
# usage: eveB_half.sh hs | dqp | dqpfull | all     outputs results/hall_dec3/half/*_B_c050.txt, log results/hall_dec3/half/eveB.log
#   hs      hs3g_b.py (H1)/(H2) checker B on [60, 1500] at c = 1/2, 0.49, c6 = 2021/4200
#   dqp     dqp_B.py, q = 2, 4, 3 at c = 1/2: certified pass at n0, certified failure at n0-1, 45 (q = 3: 12) uniform
#           n in [n0, 200000] and in [200001, H_q] (H_q = hand-over point)
#   dqpfull dqp_B.py at every n of [623, 700] for q = 2 (the band start region; 4000 uniform draws, the output gives
#           the number of distinct n, 78 = all)
R=/path/to/erdos-708/results/hall_dec3/half; LOG=$R/eveB.log
cd /path/to/erdos-708/src/hall_dec3/half
job() { local f=$1; shift; local s=$(date +%s); timeout 1800 nice -n 19 python3 -B "$@" >> $f 2>&1; local rc=$?
        echo "$(date -u +%FT%TZ) rc $rc $(( $(date +%s) - s )) s :: $*" >> $LOG; }
run_hs() { for c in 1/2 49/100 2021/4200; do job $R/hs3g_B.txt hs3g_b.py $c 60 1500; done; }
run_dqp() { c=1/2; tag=c050
  for q in 2 4 3; do
    case $q in 4) h=63735044;; 3) h=1391829;; 2) h=2483346;; esac
    n0=$(grep -o "row holds on \[[0-9]*" $R/D${q}P_A_${tag}_lo.txt | head -1 | grep -o "[0-9]*$")
    out=$R/D${q}P_B_${tag}.txt; : > $out
    if [ $q = 3 ]; then k=12; else k=45; fi
    job $out dqp_B.py $q pass $c $n0
    if [ $q = 4 ]; then job $out dqpf.py 20 $R/../d4low/vvs_q4.txt B-fail $c $((n0 - 1))   # A-guided piece, then B's own scan
    else job $out dqp_B.py $q fail $c $((n0 - 1)); fi
    job $out dqp_B.py $q sample $c $n0 200000 $k 1
    job $out dqp_B.py $q sample $c 200001 $h $k 2
  done; }
run_dqpfull() { c=1/2
  job $R/D2P_B_c050_every623_700.txt dqp_B.py 2 sample $c 623 700 4000 3 ; }
case $1 in
  all) run_hs; run_dqp ;;
  *) for s in "$@"; do run_$s; done ;;
esac
echo "$(date -u +%FT%TZ) EVEB $* DONE" >> $LOG
