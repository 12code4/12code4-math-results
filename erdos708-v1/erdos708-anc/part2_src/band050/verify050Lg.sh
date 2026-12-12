#!/bin/bash
# copy of band050/verify050.sh for a run of drive050Lg.sh (work050L, cert2g); else as verify050.sh, which says: checks a run of drive050c2.sh (modelled on below_n0/pilot060/verify060.sh): per block and offset the output (n, M, mask)
# keys equal the work-list lines that cert.c was given (line index = o mod 4, n in the block), every line has X=0 and no
# FAILS field, every stderr is empty; with no arguments, all lines of work050.tsv must be covered exactly once (with
# "nlo nhi", only the lines with n in [nlo, nhi]).  Prints totals (S, F, C, X, points with C > 0, max nodes/n^2, slowest
# point, summed time).  RUN=<dir> overrides the run dir (tests only).
# usage: verify050Lg.sh [nlo nhi]
D=/path/to/runs/pilot050; L=/path/to/runs/lever050/work050L.tsv; R=${RUN:-$D/run050L}
# (15,114) X=7 and (15,117) X=1 are expected (settled by Theorem TV, Entries 282-283), so they are excluded from the X/FAILS test.
EXC="^15\t11[47]\t"
NLO=${1:-0}; NHI=${2:-1000000}
tot=0; bad=0; nb=0
for f in $R/n*_o0.txt; do tag=$(basename $f _o0.txt); a=${tag#n}; a=${a%_*}; b=${tag##*_}; nb=$((nb+1))
  [ -f $R/$tag.done ] && [ "$(cat $R/${tag}_o?.rc | sort -u)" = 0 ] || { echo "BAD $tag not done or nonzero exit"; bad=$((bad+1)); continue; }
  for o in 0 1 2 3; do
    exp=$(awk -v a=$a -v b=$b -v o=$o '(NR-1)%4==o && $1>=a && $1<=b {print $1" "$2" "$3}' $L | md5sum | cut -c1-32)
    got=$(awk -F'\t' '{print $1" "$2" "$3}' $R/${tag}_o$o.txt | md5sum | cut -c1-32)
    nl=$(wc -l < $R/${tag}_o$o.txt); tot=$((tot+nl))
    nx=$(grep -Pv "$EXC" $R/${tag}_o$o.txt | grep -v "X=0 " | wc -l); nf=$(grep -Pv "$EXC" $R/${tag}_o$o.txt | grep -c FAILS); es=$(wc -c < $R/${tag}_o$o.err)
    if [ "$exp" != "$got" ] || [ $nx -ne 0 ] || [ $nf -ne 0 ] || [ $es -ne 0 ]; then
      echo "BAD $tag o$o keys=$([ $exp == $got ] && echo ok || echo MISMATCH) nonX0=$nx fails=$nf err=$es"; bad=$((bad+1)); fi
  done; done
want=$(awk -v a=$NLO -v b=$NHI '$1>=a && $1<=b' $L | wc -l)
echo "list 050L (n in [$NLO, $NHI]): blocks $nb, output lines $tot (work list $want), bad $bad"
[ $tot -eq $want ] || echo "BAD: line total differs from the work list"
cat $R/n*_o?.txt | awk -F'\t' '{split($4,f," "); for(i in f){split(f[i],kv,"="); v[kv[1]]=kv[2]}
  S+=v["S"]; F+=v["F"]; C+=v["C"]; X+=v["X"]; if(v["C"]>0) pc++; r=v["nodes"]/($1*$1); if(r>mr){mr=r; mk=$1" "$2}
  t+=$5; if($5>mt){mt=$5; tk=$1" "$2}} END{printf "points %d S %d F %d C %d X %d; points with C>0 %d; max nodes/n^2 %.2f at (%s); slowest %.3f s at (%s); summed time %.0f s\n", NR, S, F, C, X, pc, mr, mk, mt, tk, t}'
