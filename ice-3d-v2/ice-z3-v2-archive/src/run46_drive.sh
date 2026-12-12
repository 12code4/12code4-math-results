#!/bin/sh
# 4x6 cross-section, all sectors 0..12 (sectors 13..24 follow by complement symmetry)
cd /mnt/project-files/ice-z3/run46
for spec in "12 40" "11 30" "10 25" "9 20" "8 16" "7 14" "6 12" "5 12" "4 12" "3 12" "2 12" "1 12" "0 6"; do
  set -- $spec
  [ -s out_p$1.txt ] && continue
  /tmp/claude-0/s/490659693975/scratchpad/ice_sec 4 6 $1 $2 v_p$1.bin > out_p$1.tmp 2> log_p$1.txt && mv out_p$1.tmp out_p$1.txt
done
echo ALLDONE > done.txt
