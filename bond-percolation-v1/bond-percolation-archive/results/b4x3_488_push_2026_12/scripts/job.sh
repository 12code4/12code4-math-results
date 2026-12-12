#!/bin/bash
# job.sh NAME : runs the driver (via the guard wrapper) with the args in $S/args/NAME (one per line)
S=/tmp/claude-0/s/115505706855/scratchpad/perc
R=/home/user/math-lab/problems/percolation
OUT=$R/results/b4x3_488_push_2026_12
TO=${TO:-5400}
mapfile -t A < $S/args/$1
cd $R/src
{ echo "# started $(date -u +%FT%TZ), repo HEAD $(git -C $R rev-parse --short HEAD), timeout $TO s, nice 19, run under flock /home/user/heavy.lock (one holder for both concurrent jobs of the round)"
  timeout $TO nice -n 19 python3 b4x3_guard_wrap_2026_12_claude.py "${A[@]}" 2>&1
  echo "rc $?  finished $(date -u +%FT%TZ)"; } > $OUT/$1.txt
