#!/usr/bin/env python3
"""Referee C(iv): extended-precision (x87 long double + iterative refinement) recomputation of ALL
loop weights at z_c; compare with stored upper bounds exactly (stored float -> long double is exact).
Usage: cert_weights_ld.py CERTDIR green.json"""
import sys, gzip, json, time
import numpy as np
sys.path.insert(0, '/tmp/referee_h')
from loopw_ld import LoopWLD
cert, gfile = sys.argv[1], sys.argv[2]
meta = json.load(open(cert + '/meta.json')); d, k = meta['d'], meta['k']
g = json.load(open(gfile)); assert g['d'] == d
C = {tuple(int(t) for t in kk.split(',')): v for kk, v in g['C'].items()}
lw = LoopWLD(d, None, C, g['N'])
def parse(line):
    line = line.strip()
    return tuple((int(a), int(s)) for a, s in (t.split(':') for t in line.split(','))) if line else ()
states = [parse(l) for l in gzip.open(cert + '/states.txt.gz', 'rt')]
def sites(word):
    pos = [0] * d; out = []
    for a, s in reversed(word):
        pos[a] -= s; out.append(list(pos))
    return out
stored = {}
for line in gzip.open(cert + '/weights.txt.gz', 'rt'):
    i, e, h = line.rstrip('\n').split('\t')
    stored.setdefault(int(i), []).append((tuple(int(c) for c in e.split(',')), float.fromhex(h)))
dirs = []
for i in range(d):
    for s in (1, -1):
        v = [0] * d; v[i] = s; dirs.append(tuple(v))
didx = {v: j for j, v in enumerate(dirs)}
bym = {}
for i in range(len(states)): bym.setdefault(len(states[i]), []).append(i)
Bt = {4: 48, 5: 32, 6: 20}[d]
t0 = time.time(); rels = []; minrel = (np.inf, None); maxres = 0
for m, lst in sorted(bym.items()):
    for j in range(0, len(lst), Bt):
        chunk = lst[j:j + Bt]
        A = np.array([sites(states[i]) for i in chunk], dtype=np.int64).reshape(len(chunk), m, d)
        W = lw.weights_batch(A)
        if m > 0: maxres = max(maxres, lw.last_resid)
        for r, i in enumerate(chunk):
            for e, up in stored[i]:
                mine = W[r, didx[e]]
                rel = float((np.longdouble(up) - mine) / mine)
                rels.append(rel)
                if rel < minrel[0]: minrel = (rel, (i, e, up, mine))
rels = np.array(rels)
print('d', d, 'k', k, 'states', len(states), 'pairs', len(rels), 'time %.1fs' % (time.time() - t0))
print('max refinement residual %.2e' % maxres)
print('pairs with stored < mine (long double):', int((rels < 0).sum()))
print('min relative margin %.4e at state %s step %s stored %r mine %s' % (minrel[0], minrel[1][0], minrel[1][1], minrel[1][2], repr(minrel[1][3])))
print('quantiles [min,0.1%%,50%%,max]: %.4e %.4e %.4e %.4e' % (rels.min(), np.quantile(rels, .001), np.median(rels), rels.max()))
