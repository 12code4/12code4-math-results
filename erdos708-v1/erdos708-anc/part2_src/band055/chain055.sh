#!/bin/bash
# band055: the one-core jobs run for the note, in two parts (each step its own process, nice 19).
# usage: chain055.sh build | rows
S=/path/to/erdos-708/src/hall_dec3/band055; LOG=/path/to/erdos-708/results/hall_dec3/band055/chain.log
step() { s=$(date +%s); "$@"; echo "$* rc $? $(( $(date +%s) - s )) s $(date -u +%FT%TZ)" >> $LOG; }
cd $S
case $1 in
  build) step ./build055.sh ;;
  rows)
    step env STEP=d4pA ./run_rows055.sh
    step env STEP=vvs ./run_rows055.sh
    step env STEP=d4pB_11_20 ./run_rows055.sh
    step env STEP=d4pBr_11_20 NA=518 NB=575 ./run_rows055.sh
    step env STEP=d4pBr_11_20 NA=576 NB=633 ./run_rows055.sh
    step env STEP=xv7 ./run_rows055.sh
    step env STEP=x6c NS=60 ./run_rows055.sh
    step env STEP=hs4 ./run_rows055.sh ;;
esac
echo "CHAIN $1 DONE" >> $LOG
