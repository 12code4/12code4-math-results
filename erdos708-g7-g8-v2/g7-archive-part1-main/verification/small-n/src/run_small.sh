#!/usr/bin/env bash
# Appendix A computations of the v2 preprint (run from verify-g7/small-n). Logs to results/.
set -u
X=../exact/src; R=../refA/src; O=results
log() { f=$1; shift; echo "\$ $*" >> $O/$f; t0=$(date +%s); "$@" >> $O/$f 2>&1; echo "[exit $?, $(( $(date +%s)-t0 )) s]" >> $O/$f; }
: > $O/c_a1_tri13.txt; log c_a1_tri13.txt python3 -I src/tri13.py $X 200
: > $O/c_a4_gs_cross.txt; log c_a4_gs_cross.txt python3 -I src/gs_cross.py $R $X 400
: > $O/c_a5_windows.txt; log c_a5_windows.txt python3 -I src/lw.py $X
log c_a5_windows.txt python3 -I -c "import sys; sys.path.insert(0,'$X'); import hdp; print('(323,391,437) x=11893507', hdp.h_window([323,391,437],11893507)[0])"
# exhaustive solver runs (bin = gcc -O2 build of ../exact/src): t2_n3.txt = task2 3 60 3 4,
# t2_n4.txt = task2 5 150 4 6 (stopped by timeout after M=134), t2_n5*.txt = task2 6 40 5 7 6 and 41 150 5 7 6 (stopped);
# g(6): lines.txt from g6_sets.py $R 400 50000000; batch_T9.txt / batch_exact.txt from ../exact batch.
