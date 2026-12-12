#!/bin/bash
# band070: certify the new rows D3L, D2nL, D2cL, D1L at c = 7/10 and 2/3 with checkers A and B (one core, nice 19).
# Each row: A sweep from LO to HI (HI = where an older proved row takes over), A failure certificate at n0 - 1,
# B pass at n0 (with A's grid point), B failure certificate at n0 - 1, B on 300 log-uniform n in [n0, HI].
export PYTHONDONTWRITEBYTECODE=1
cd "$(dirname "$0")"
R=../../../results/hall_dec3/band070
run() {  # row c lo hi tag
  row=$1; c=$2; lo=$3; hi=$4; tag=$5; out=$R/${row}_${tag}.txt
  ROW=$row nice -n 19 python3 d3l_A.py sweep $c $lo $hi > $out 2>&1
  lf=$(grep -o 'last failing n = [0-9None]*' $out | awk '{print $5}')
  gp=$(grep -o '(\([0-9/]*\), \([0-9/]*\)): [0-9]*' $out | sort -t: -k2 -n | tail -1 | sed 's/[(),:]/ /g' | awk '{print $1, $2}')
  if [ "$lf" != "None" ]; then
    n0=$((lf + 1))
    ROW=$row nice -n 19 python3 d3l_A.py fail $c $lf >> $out 2>&1
    ROW=$row nice -n 19 python3 d3l_B.py fail $c $lf >> $out 2>&1
  else n0=$lo; fi
  ROW=$row nice -n 19 python3 d3l_B.py pass $c $n0 $gp >> $out 2>&1
  ROW=$row nice -n 19 python3 d3l_B.py sample $c $n0 $hi 300 7 $gp >> $out 2>&1
}
run D3L 7/10 400 188716 070
run D3L 2/3 400 258744 23
run D2nL 7/10 60 3000 070
run D2nL 2/3 60 3000 23
run D2cL 7/10 40 3000 070
run D2cL 2/3 40 3000 23
run D1L 7/10 30 3000 070
run D1L 2/3 30 3000 23
echo done > $R/DONE_after
