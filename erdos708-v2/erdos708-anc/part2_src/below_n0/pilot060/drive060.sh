#!/bin/bash
# Band checks below the S36 band starts: cert.c (unchanged, as committed in 88fd6a02) on work065.tsv
# (0.65 n^2 <= M < (2/3) n^2, n = 15..379) or work060.tsv (0.6 n^2 <= M < 0.65 n^2, n = 15..446), both made by
# worklist060.py.  Modelled on pilot067/drive067.sh.
# usage: drive060.sh {065|060} [nlo nhi width]   defaults: 15 <379|446> 25  (n-blocks [a, a+width-1], 4 offsets = stride 4)
# Resumable: a block with a .done marker in the run dir is skipped; an interrupted block is rerun from scratch.
# Outputs: /path/to/runs/pilot060/run<list>/n<a>_<b>_o<o>.txt/.err, wall.txt (RUN=<dir> overrides
# the run dir, for tests only).  Verify with verify060.sh <list>.
# Cost (pilot060 note s.4, heuristic): 065 about 2-3 h on 4 cores, every 25-block < 1 h; 060 about 2.5-3.5 days on
# 4 cores, 25-blocks up to ~20 h above n = 340: if the ~1 h per-job rule applies, run e.g.
# drive060.sh 060 15 214 25; drive060.sh 060 215 314 5; drive060.sh 060 315 446 1  (one n is ~0.4-0.8 h at the top).
set -u
LST=${1:-}
case "$LST" in
  065) NDEF=379; LSHA=549ee6d80e7c21510e769de59375b4231700d6b04197fbcbc87ee578f53a3fa5 ;;    # work065.tsv (103,914 lines)
  060) NDEF=446; LSHA=896c380da3b5da3f1de6d1d2388736d9c1ccd15f4dcf3bce7136ad1282746d92 ;;    # work060.tsv (445,008 lines)
  065y) NDEF=239; LSHA=a4a2b55db3d473c07a8b8014e18b65ece7be538a7a1f1b2afbc8e82ae445db75 ;;    # work065y.tsv (26,252 lines; S41 recount of work065)
  060y) NDEF=289; LSHA=27cea053cd0bc7c5e77a094db8add658a50a8842dc32b0e9aa90ec4397b5ae7b ;;    # work060y.tsv (121,825 lines; S40 recount of work060)
  *) echo "usage: drive060.sh {065|060|065y|060y} [nlo nhi width]"; exit 1 ;;
esac
NLO=${2:-15}; NHI=${3:-$NDEF}; W=${4:-25}
SRC=/path/to/erdos-708/src/hall_dec3/below_n0
D=/path/to/runs/pilot060
L=$D/work$LST.tsv; R=${RUN:-$D/run$LST}
CSHA=411619e307a9556a90918825e340460da3e0361bdfe49c60e166b8c6ae595cf4     # pilot090/cert.c at 88fd6a02
echo "$LSHA  $L" | sha256sum -c --quiet || { echo "work$LST.tsv hash mismatch: regenerate with worklist060.py $LST"; exit 1; }
echo "$CSHA  $SRC/pilot090/cert.c" | sha256sum -c --quiet || { echo "cert.c differs from 88fd6a02"; exit 1; }
BIN=$(mktemp -d); gcc -O2 -o $BIN/cert $SRC/pilot090/cert.c || exit 1
mkdir -p $R
echo "START list $LST $NLO..$NHI width $W $(date -u +%FT%TZ) host $(hostname) cores $(nproc)" >> $R/wall.txt
for ((a=NLO; a<=NHI; a+=W)); do
  b=$((a+W-1)); [ $b -gt $NHI ] && b=$NHI
  tag=n${a}_${b}
  [ -f $R/$tag.done ] && continue
  s=$(date +%s)
  for o in 0 1 2 3; do nice -n 19 $BIN/cert $L 4 $o $a $b > $R/${tag}_o$o.txt 2> $R/${tag}_o$o.err & done; wait
  echo "$tag wall $(( $(date +%s)-s )) s $(date -u +%FT%TZ)" >> $R/wall.txt
  touch $R/$tag.done
done
echo "ALL $NLO..$NHI done $(date -u +%FT%TZ)" >> $R/wall.txt
rm -rf $BIN
