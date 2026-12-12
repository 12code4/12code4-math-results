#!/bin/bash
# Referee of Entry 284: re-check the two failure certificates with own code (split_ref.failcert_split), plus exact K4/D3lem.
cd /path/to/erdos-708/src/hall_dec3/referee_lever050
R=/path/to/erdos-708/results/hall_dec3/referee_lever050
T="timeout 1700 nice -n 19 python3 -B"
{
python3 -c "
n,M=414,94267; print('n=414 M0=94267: K4 71M >= 20(2n-1)(n+15):', 71*M >= 20*(2*n-1)*(n+15), '(%d vs %d)'%(71*M,20*(2*n-1)*(n+15)))
n,M=495,122513; print('n=495 M0=122513: D3lem 2M >= n(n+3):', 2*M >= n*(n+3), '(%d vs %d)'%(2*M,n*(n+3)), '; Mlo = ceil(n^2/2) =', -(-n*n//2))
"
$T split_ref.py s38 failcert 94267 414 223
$T split_ref.py half failcert 94267 414 205
$T split_ref.py half failcert 122513 495 227
} > $R/failcert_ref.txt 2>&1
echo DONE >> $R/failcert_ref.txt
