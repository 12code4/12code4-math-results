#!/usr/bin/env bash
# One bridges_per.c run (nice 19) with a memory cap, its command line, wall time and peak RSS logged into OUT
# (Claude, machine 3, 2026-11-26).  Usage: run1.sh VMEM_KB OUT BPER ARGS...
# The first line of OUT repeats the command; the last lines give wall/user time, maxrss and the return code.
set -u
VM=$1; OUT=$2; shift 2
ulimit -v "$VM"
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-1}
echo "## $(date -u +%FT%TZ) start (ulimit -v $VM, OMP_NUM_THREADS=$OMP_NUM_THREADS, host $(hostname), $(nproc) cores): $*" > "$OUT"
nice -n 19 python3 -c "import resource,subprocess,sys,time;t=time.time();r=subprocess.run(sys.argv[1:]);u=resource.getrusage(resource.RUSAGE_CHILDREN);print(f'## rtime wall={time.time()-t:.1f}s user={u.ru_utime:.1f}s maxrss={u.ru_maxrss/1024:.0f}MB rc={r.returncode}',flush=True)" \
  "$@" >> "$OUT" 2>&1
echo "## $(date -u +%FT%TZ) done" >> "$OUT"
