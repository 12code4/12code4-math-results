#!/bin/bash
set -u
D=/tmp/rt/jobs; R=../../results/referee_2026_12_07
cd "$(dirname "$0")"
for j in 4612low_Q 4612upA_Q 4612upB_Q; do
  s=$(date +%s.%N); ./glue $D/$j.txt $D/$j.bin > $D/$j.sum 2> $D/$j.err
  echo "$j: $(cat $D/$j.sum) wall $(echo "$(date +%s.%N) - $s" | bc) s; $(tail -1 $D/$j.err)" >> $R/glue.log
done
e() { awk '{for(i=1;i<=NF;i++) if($i=="err_bound_ulps") print $(i+1)}' $D/$1.sum; }
fl() { s=$(date +%s.%N); ./flow $1 $D/$2.bin $(e $2) $D/$3.bin $(e $3) $4 96 $5 >> $R/flow.log 2>> $R/flow.time.log; echo "$5 wall $(echo "$(date +%s.%N) - $s" | bc) s" >> $R/flow.time.log; }
fl 12 4612low_P 4612low_Q lower 4612_F_lower_0.6830313
fl 12 4612lowCTRL_P 4612low_Q lower CONTROL_4612_F_lower_0.6830314
fl 12 4612up_P 4612upA_Q upper 4612_F_upper_0.7079776
fl 12 4612upCTRL_P 4612upA_Q upper CONTROL_4612_F_upper_0.7079775
fl 12 4612up_P 4612upB_Q upper ORIENT_B_4612_F_upper_0.7079776
echo ALLDONE4612 >> $R/flow.log
