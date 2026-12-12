#!/usr/bin/env bash
# Round-2 scouting calibrations (Claude, 2026-11-26): one small run per option, 1 core, 4.4 GB cap, 15 min cap.
# Usage (from the repo root): bash problems/saw/src/round2_claude/run_calibrations.sh BINDIR OUTDIR
#   BINDIR holds bb (bridges_beam.c), pt_auto (pt_auto.c) and bper (bridges_per.c), built as in results/round2_claude/BUILD.txt.
set -u
B=$1; OUT=$2; D=problems/saw/src
ulimit -v 4400000
T="timeout 900"
rt() { python3 -c "import resource,subprocess,sys,time;t=time.time();r=subprocess.run(sys.argv[1:]);u=resource.getrusage(resource.RUSAGE_CHILDREN);print(f'## rtime wall={time.time()-t:.1f}s user={u.ru_utime:.1f}s maxrss={u.ru_maxrss/1024:.0f}MB rc={r.returncode}',flush=True)" "$@"; }
# (a) Z^2 bridges, beamed top span, full production pipeline at L = 14 (K = 0.5 S_14, S_14 = 739833)
{ echo "## (a) bb --threads 1 --brun 14 --pred 2.62449 --keep 369916 --eps 1e-8"; rt $T $B/bb --threads 1 --brun 14 --pred 2.62449 --keep 369916 --eps 1e-8; } > $OUT/calib_a_z2_beam_L14.txt 2>&1
python3 $D/bridges_post.py post $OUT/calib_a_z2_beam_L14.txt >> $OUT/calib_a_z2_beam_L14.txt 2>&1
# (b) Z^3 upper bound, policy 3, k = 14
{ echo "## (b) PT_POLICY=3 OMP_NUM_THREADS=1 pt_auto zd 3 14"; PT_POLICY=3 OMP_NUM_THREADS=1 rt $T $B/pt_auto zd 3 14; } > $OUT/calib_b_z3_p3_k14.txt 2>&1
# (c) Theorem H, Z^3, float numerics (no certificate), k = 9, 10
{ echo "## (c) z3_lower.py auto --d 3 --k 9,10"; rt $T python3 $D/z3_lower.py auto --d 3 --k 9,10; } > $OUT/calib_c_z3H_k9_10.txt 2>&1
# (d) kagome W = 21 strip sizes for start classes 0 and 1 (class 2 is extrapolated; it does not fit in 4 GB)
{ echo "## (d) bper kagome36 1 1 1 -1 --threads 1 --starts 0,1 --wmin 21 --struct 21"; rt $T $B/bper $D/lattices/kagome36.lat 1 1 1 -1 --threads 1 --starts 0,1 --wmin 21 --struct 21; } > $OUT/calib_d_kagome_W21_struct.txt 2>&1
echo "## all calibrations done $(date -u +%FT%TZ)" >> $OUT/calib_d_kagome_W21_struct.txt
