#!/usr/bin/env bash
# Driver for c-run.yml: validation + certified run of bridges_per.c for one lattice / height config.
# Usage (from the repo root, after building ./bper):
#   bash problems/saw/src/ci_bridges_per.sh LAT "HA HB SC SD" OFF WMAX PRED [VALW VALN]
#   OFF = comma list of class offsets or "-" for none.
# Prints the raw bper output, the series-vs-brute validation and the exact post-processing.
set -u
LAT=$1; H=$2; OFF=$3; WMAX=$4; PRED=$5; VALW=${6:-3}; VALN=${7:-9}
D=problems/saw/src
OFFARG=""; BOFF=""
if [ "$OFF" != "-" ]; then OFFARG="--off $OFF"; BOFF="--off=$OFF"; fi
set -- $H
echo "## config: lattice $LAT h=($1,$2) s=($3,$4) off=$OFF Wmax=$WMAX pred=$PRED"
echo "## validation: TM series vs brute force (W <= $VALW, n <= $VALN)"
./bper $D/lattices/$LAT.lat $1 $2 $3 $4 $OFFARG --series $VALW $VALN > ser_$LAT.txt
python3 $D/bridges_per_brute.py $D/lattices/$LAT.lat $1 $2 $BOFF --wmax $VALW --nmax $VALN --ser ser_$LAT.txt
echo "## production"
./bper $D/lattices/$LAT.lat $1 $2 $3 $4 $OFFARG --run $WMAX $PRED --newton 2 --eps 1e-9 | tee run_$LAT.txt
echo "## exact post-processing"
python3 $D/bridges_per_post.py post run_$LAT.txt --cert-out cert_$LAT.txt
cat cert_$LAT.txt
