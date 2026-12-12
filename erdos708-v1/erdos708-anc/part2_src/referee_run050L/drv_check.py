#!/usr/bin/env python3
"""Driver-exact rerun check: for n in argv[2:], the rerun 'cert2g work050L.tsv 4 o n n' (files <dir>/n<n>_o<o>.txt,
.err, .rc in argv[1]) must equal, line for line and in order, the lines with that n in the run's block file
n<a>_<b>_o<o>.txt, in every field except the per-point time; .err empty, rc 0."""
import sys
RUN = '/path/to/runs/pilot050/run050L'
d = sys.argv[1]; bad = 0
for n in map(int, sys.argv[2:]):
    a = 201 + 5 * ((n - 201) // 5); b = a + 4
    for o in range(4):
        rec = [l.rstrip('\n').split('\t') for l in open('%s/n%d_%d_o%d.txt' % (RUN, a, b, o)) if l.split('\t')[0] == str(n)]
        got = [l.rstrip('\n').split('\t') for l in open('%s/n%d_o%d.txt' % (d, n, o))]
        strip = lambda L: [x[:4] + x[5:] for x in L]
        ok = strip(rec) == strip(got)
        err = open('%s/n%d_o%d.err' % (d, n, o)).read(); rc = open('%s/n%d_o%d.rc' % (d, n, o)).read()
        ok = ok and err == '' and rc == '0\n'
        bad += not ok
        print('n=%d o%d: %d lines rerun, %d in run block n%d_%d: %s (rerun time %.1f s, recorded %.1f s)'
              % (n, o, len(got), len(rec), a, b, 'IDENTICAL except time' if ok else 'DIFFER', sum(float(x[4]) for x in got), sum(float(x[4]) for x in rec)))
print('BAD', bad)
