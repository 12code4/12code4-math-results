#!/bin/bash
# Check a bridge run: every list line has exactly one output line with the same n, M, mask; X = 0 on every line;
# empty .err files.  usage: verify_bridge.sh band
set -u
B=${1:?band}; D=/path/to/runs/bridge; L=$D/bridge$B.tsv; R=${RUN:-$D/run$B}
python3 - "$L" "$R" <<'PY'
import sys, glob, os
L, R = sys.argv[1], sys.argv[2]
want = {}
for l in open(L):
    n, M, m = l.split(); want[(int(n), int(M))] = int(m)
got = {}; bad = []; dup = 0; xs = 0; t = 0.0
for f in sorted(glob.glob(R + '/n*_o*.txt')):
    for l in open(f):
        p = l.rstrip('\n').split('\t'); k = (int(p[0]), int(p[1]))
        if k in got: dup += 1
        got[k] = int(p[2]); x = int(p[3].split('X=')[1].split()[0]); t += float(p[4].split()[0] if p[4] else 0)
        if x != 0: xs += 1; bad.append(k)
errs = [f for f in glob.glob(R + '/*.err') if os.path.getsize(f) > 0]
miss = [k for k in want if k not in got]; extra = [k for k in got if k not in want]
mm = [k for k in want if k in got and got[k] != want[k]]
print('list %d, outputs %d, missing %d, extra %d, mask mismatch %d, duplicates %d, X>0 %d, nonempty .err %d, core-s %.0f'
      % (len(want), len(got), len(miss), len(extra), len(mm), dup, xs, len(errs), t))
print('X>0 points:', bad[:20]); print('missing (first 10):', sorted(miss)[:10])
sys.exit(0 if not (miss or extra or mm or dup or xs or errs) else 1)
PY
