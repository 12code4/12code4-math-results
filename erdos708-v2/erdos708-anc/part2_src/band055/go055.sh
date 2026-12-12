#!/bin/bash
# band055: one command for the work055 build and the cert.c pilot, to start once the 0.6 run has finished
# (builder 2026-12-04 evening; notes/band055-claude-2026-12-04.md, "Builder 2026-12-04 evening").
# usage: go055.sh build | pilot | all        env: NHI (default 517 = certified 0.55 start - 1), PAR (parallel chunk
#        processes / pilot processes, default 3), all nice 19.  Each step is one heavy job (PAR cores) of <= ~1 h.
#   build : worklist055.py in n-chunks, PAR at a time (build055.sh, one chunk per process; done chunks are skipped),
#           then concatenate in n order -> work055.tsv, thr055.tsv, SHA256SUMS.txt in the shared folder; the list hash
#           is written into drive055.sh (placeholder __LSHA__); smoke test drive055.sh / verify055.sh on n = 15..20 in a
#           scratch run dir.
#   pilot : sample055.py -> pilot_sample055.tsv; cert.c (88fd6a02, hash-checked) on the sample, PAR offsets mod PAR,
#           -> results/hall_dec3/band055/pilot/pilot_out055.txt; est055.py -> estimate055.txt.  The sample's largest-n
#           points can be slow (minutes each) [heuristic].
set -u
NHI=${NHI:-517}; PAR=${PAR:-3}
S=/path/to/erdos-708/src/hall_dec3/band055
SRC=/path/to/erdos-708/src/hall_dec3/below_n0
D=/path/to/runs/pilot055; P=$D/parts
RP=/path/to/erdos-708/results/hall_dec3/band055/pilot; mkdir -p $RP $P
CSHA=411619e307a9556a90918825e340460da3e0361bdfe49c60e166b8c6ae595cf4     # pilot090/cert.c at 88fd6a02
chunks() { local c="15:121 122:289 290:339 340:379 380:409 410:439 440:464 465:489" a b
  if [ $NHI -le 489 ]; then echo "15:121 122:289 290:$NHI"; return; fi
  a=490; while [ $a -le $NHI ]; do b=$((a + 13)); [ $b -gt $NHI ] && b=$NHI; c="$c $a:$b"; a=$((b + 1)); done; echo $c; }
do_build() {
  CH=$(chunks); echo "go055 build NHI=$NHI PAR=$PAR chunks $CH $(date -u +%FT%TZ)" >> $D/build.log
  for ch in $CH; do
    $S/build055.sh $ch &
    while [ $(jobs -rp | wc -l) -ge $PAR ]; do wait -n; done
  done; wait
  for ch in $CH; do [ -f $P/w_${ch%:*}_${ch#*:}.done ] || { echo "chunk $ch not done: see $D/build.log"; exit 1; }; done
  : > $D/work055.tsv; : > $D/thr055.tsv
  for ch in $CH; do lo=${ch%:*}; hi=${ch#*:}
    cat $P/w_${lo}_${hi}.tsv >> $D/work055.tsv
    if [ ! -s $D/thr055.tsv ]; then cat $P/t_${lo}_${hi}.tsv >> $D/thr055.tsv; else grep -v '^#' $P/t_${lo}_${hi}.tsv >> $D/thr055.tsv; fi
  done
  (cd $D && sha256sum work055.tsv thr055.tsv > SHA256SUMS.txt; wc -l work055.tsv >> build.log; cat SHA256SUMS.txt >> build.log)
  cp $D/thr055.tsv $D/SHA256SUMS.txt /path/to/erdos-708/results/hall_dec3/band055/
  L=$(awk '$2 == "work055.tsv" {print $1}' $D/SHA256SUMS.txt)
  sed -i "s/^NDEF=[0-9]*; LSHA=[^ ]*/NDEF=$NHI; LSHA=$L/" $S/drive055.sh
  T=$(mktemp -d); RUN=$T/run PROCS=$PAR $S/drive055.sh 15 20 3 && RUN=$T/run $S/verify055.sh 15 20 | tee $RP/smoke_15_20.txt
  rm -rf $T; }
do_pilot() {
  L=$D/work055.tsv; [ -s $L ] || { echo "no work055.tsv: run go055.sh build first"; exit 1; }
  python3 -B $S/sample055.py $L > $RP/pilot_sample055.tsv 2> $RP/pilot_sample055.log
  echo "$CSHA  $SRC/pilot090/cert.c" | sha256sum -c --quiet || { echo "cert.c differs from 88fd6a02"; exit 1; }
  B=$(mktemp -d); gcc -O2 -o $B/cert $SRC/pilot090/cert.c || exit 1
  s=$(date +%s)
  for ((o=0; o<PAR; o++)); do nice -n 19 $B/cert $RP/pilot_sample055.tsv $PAR $o 15 $NHI > $B/o$o.txt 2> $B/o$o.err & done; wait
  cat $B/o*.err > $RP/pilot_err055.txt; sort -t$'\t' -k1,1n -k2,2n $B/o*.txt > $RP/pilot_out055.txt
  echo "pilot: $(wc -l < $RP/pilot_out055.txt) points, wall $(( $(date +%s) - s )) s on $PAR procs, $(date -u +%FT%TZ)" >> $RP/pilot_wall055.txt
  rm -rf $B
  python3 -B $S/est055.py $L $RP/pilot_sample055.tsv $RP/pilot_out055.txt > $RP/estimate055.txt; cat $RP/estimate055.txt; }
case ${1:-} in
  build) do_build ;;
  pilot) do_pilot ;;
  all) do_build && do_pilot ;;
  *) echo "usage: go055.sh build | pilot | all"; exit 2 ;;
esac
