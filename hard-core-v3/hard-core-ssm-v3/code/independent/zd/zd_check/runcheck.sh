#!/bin/bash
# runcheck.sh tag d K "ranks" lam q lam_control nbrute
# Builds the automaton, growth bound, brute-force soundness to length nbrute, P_d bounds at lam and at
# the control, exact certificate and control. Logs in logs/<tag>-*.log.
set -u
cd "$(dirname "$0")"
tag=$1; d=$2; K=$3; R=$4; lam=$5; q=$6; lamc=$7; nb=$8
Dmax=$((2*d-1))
echo "== $tag d=$d K=$K ranks=\"$R\" lam=$lam q=$q control=$lamc brute n<=$nb  start $(date -u +%H:%M:%S)"
free -g | head -2
{ time ./zdaut $d $K "$R" out/$tag.dump 12 ; } > logs/$tag-aut.log 2>&1
grep -E "states|transitions|histogram|a_n|cpu" logs/$tag-aut.log
{ time OMP_NUM_THREADS=2 ./cert out/$tag.dump growth ; } > logs/$tag-growth.log 2>&1
grep -E "rho|EXACT" logs/$tag-growth.log
python3 psi_bounds.py $lam $q $Dmax out/P-$tag.txt 1e-6 2 > logs/$tag-P.log 2>&1
python3 psi_bounds.py $lamc $q $Dmax out/P-$tag-control.txt 1e-6 2 > logs/$tag-Pc.log 2>&1
{ time OMP_NUM_THREADS=2 ./cert out/$tag.dump weighted out/P-$tag.txt ; } > logs/$tag-cert.log 2>&1
grep -E "rho|CERT|Collatz|real" logs/$tag-cert.log
{ time OMP_NUM_THREADS=2 ./cert out/$tag.dump weighted out/P-$tag-control.txt ; } > logs/$tag-control.log 2>&1
grep -E "rho|CERT|Collatz|real" logs/$tag-control.log
{ time ./brute $d $K "$R" $nb ; } > logs/$tag-brute.log 2>&1
grep -E "u_n|c_n|violations|real" logs/$tag-brute.log
echo "== $tag done $(date -u +%H:%M:%S)"
