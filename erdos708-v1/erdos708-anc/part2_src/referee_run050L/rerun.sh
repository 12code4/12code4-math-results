#!/bin/bash
# Referee reruns for run050L.  Builds its own binaries (gcc -O2) from the repo sources into $BIN, then:
#   cert2g on the three shares pts_cert2g_<i>.tsv (stride 1, offset 0: every line, in the shuffled order);
#   cert2 (unguarded, refereed Entry 279) on the same shares;
#   cert.c (older certifier) on pts_cert.tsv and pts_cert_b.tsv.
# A point's output does not depend on the list it came from beyond its own line (checked: shuffled order, other
# neighbours than in the run); the driver-exact form 'cert2g work050L.tsv 4 o n n' is run separately (drv.sh).
# usage: rerun.sh <step> where step = build | c2g | c2 | cert ; outputs in results/.../referee_run050L/out/
set -u
SRC=/path/to/erdos-708/src/hall_dec3
R=/path/to/erdos-708/results/hall_dec3/band050/referee_run050L
BIN=${BIN:-/path/to/scratch/bin}
mkdir -p $R/out $BIN
case $1 in
  build)
    gcc -O2 -o $BIN/cert2g $SRC/band055/cert2g.c && gcc -O2 -o $BIN/cert2 $SRC/band055/cert2.c && gcc -O2 -o $BIN/cert $SRC/below_n0/pilot090/cert.c
    (gcc --version | head -1; sha256sum $SRC/band055/cert2g.c $SRC/band055/cert2.c $SRC/below_n0/pilot090/cert.c; cd $BIN && sha256sum cert2g cert2 cert) > $R/out/build.txt ;;
  c2g|c2)
    P=cert2g; [ $1 = c2 ] && P=cert2
    for i in 0 1 2; do ( nice -n 19 $BIN/$P $R/pts/pts_cert2g_$i.tsv 1 0 > $R/out/${P}_$i.txt 2> $R/out/${P}_$i.err; echo $? > $R/out/${P}_$i.rc ) & done; wait ;;
  cert)
    for s in pts_cert pts_cert_b; do nice -n 19 $BIN/cert $R/pts/$s.tsv 1 0 > $R/out/cert_$s.txt 2> $R/out/cert_$s.err; echo $? > $R/out/cert_$s.rc; done ;;
esac
