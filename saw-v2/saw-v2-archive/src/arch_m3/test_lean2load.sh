# Test of --lean2load (Claude, 2026-11-27); run from the worktree root, 1 thread, nice 19, ulimit 2 GB.
ulimit -v 2000000; export OMP_NUM_THREADS=1
T=${1:-/tmp/t_l2l}; rm -rf $T; mkdir -p $T/tab
L=problems/saw/src/lattices/3-3-4-3-4.lat; X=0x1.319ce0a25d9b7p-2
f() { grep -E "^(XC|CERT|LOW|DB) " "$1"; }
nice -n 19 build/bper4 $L 0 1 1 0 --threads 1 --starts 0 --lean --dbtoo --lean2 8 --cert 12 $X > $T/a4.txt
nice -n 19 build/bper5 $L 0 1 1 0 --threads 1 --starts 0 --lean --dbtoo --lean2 8 --cert 12 $X > $T/a5.txt
cmp <(f $T/a4.txt) <(f $T/a5.txt) && echo "T1 no-flag output identical ($(f $T/a5.txt | wc -l) lines)"
nice -n 19 build/bper5 $L 0 1 1 0 --threads 1 --starts 0 --lean --leansave $T/tab --cert 13 $X > $T/s.txt
nice -n 19 build/bper5 $L 0 1 1 0 --threads 1 --starts 0 --lean --dbtoo --lean2 8 --cert 15 $X > $T/b.txt
nice -n 19 build/bper5 $L 0 1 1 0 --threads 1 --starts 0 --lean --dbtoo --lean2 8 --lean2load $T/tab --cert 15 $X > $T/c.txt
grep -c "^# leanload" $T/c.txt
cmp <(f $T/b.txt) <(f $T/c.txt) && echo "T2 lean2load = build ($(f $T/c.txt | wc -l) lines)"
python3 - $T/tab/lean_i0_W13.bin <<'PY'
import sys; p=sys.argv[1]; b=bytearray(open(p,'rb').read()); b[len(b)//2]^=1; open(p,'wb').write(b)
PY
nice -n 19 build/bper5 $L 0 1 1 0 --threads 1 --starts 0 --lean --lean2 8 --lean2load $T/tab --cert 15 $X > $T/d.txt 2>&1; echo "T3 rc=$? $(tail -n 1 $T/d.txt)"
