#!/bin/bash
# sequential: glue every job, then the flow checks. Logs to results/referee_2026_12_07/
set -u
D=/tmp/rt/jobs; R=../../results/referee_2026_12_07; mkdir -p $R
cd "$(dirname "$0")"
for j in 488B3x3low_Q 488B3x3low_P 488B3x3lowCTRL_P 4612low_Q 4612low_P 4612lowCTRL_P 4612upA_Q 4612upB_Q 4612up_P 4612upCTRL_P 488B4x3low_Q 488B4x3low_P 488B4x3lowCTRL_P 488B4x3up_Q 488B4x3up_P 488B4x3upCTRL_P; do
  s=$(date +%s.%N); ./glue $D/$j.txt $D/$j.bin > $D/$j.sum 2> $D/$j.err
  echo "$j: $(cat $D/$j.sum) wall $(echo "$(date +%s.%N) - $s" | bc) s; $(tail -1 $D/$j.err)" >> $R/glue.log
done
e() { awk '{for(i=1;i<=NF;i++) if($i=="err_bound_ulps") print $(i+1)}' $D/$1.sum; }
fl() { # n P Q dir tag
  s=$(date +%s.%N); ./flow $1 $D/$2.bin $(e $2) $D/$3.bin $(e $3) $4 96 $5 >> $R/flow.log 2>> $R/flow.time.log; echo "$5 wall $(echo "$(date +%s.%N) - $s" | bc) s" >> $R/flow.time.log
}
fl 12 488B3x3low_P 488B3x3low_Q lower 488_B3x3_lower_0.6542313
fl 12 488B3x3lowCTRL_P 488B3x3low_Q lower CONTROL_488_B3x3_lower_0.6542314
fl 12 4612low_P 4612low_Q lower 4612_F_lower_0.6830313
fl 12 4612lowCTRL_P 4612low_Q lower CONTROL_4612_F_lower_0.6830314
fl 12 4612up_P 4612upA_Q upper 4612_F_upper_0.7079776
fl 12 4612upCTRL_P 4612upA_Q upper CONTROL_4612_F_upper_0.7079775
fl 12 4612up_P 4612upB_Q upper ORIENT_B_4612_F_upper_0.7079776
fl 14 488B4x3low_P 488B4x3low_Q lower 488_B4x3_lower_0.6542656
fl 14 488B4x3lowCTRL_P 488B4x3low_Q lower CONTROL_488_B4x3_lower_0.6542657
fl 14 488B4x3up_P 488B4x3up_Q upper 488_B4x3_upper_0.6849781
fl 14 488B4x3upCTRL_P 488B4x3up_Q upper CONTROL_488_B4x3_upper_0.6849780
echo ALLDONE >> $R/flow.log
