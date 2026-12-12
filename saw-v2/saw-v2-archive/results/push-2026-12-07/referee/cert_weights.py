#!/usr/bin/env python3
"""Referee C(iii): recompute loop weights at z_c = 1/(2d-1) for stored (state, step) pairs and
compare with stored upper bounds.
Usage: cert_weights.py CERTDIR green.json [sample_states|all] [seed] [n_mp_spot]"""
import sys, gzip, json, time
import numpy as np
sys.path.insert(0, '/tmp/referee_h')
from loopw import LoopW

cert, gfile = sys.argv[1], sys.argv[2]
samp = sys.argv[3] if len(sys.argv) > 3 else 'all'
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 0
nmp = int(sys.argv[5]) if len(sys.argv) > 5 else 0
meta = json.load(open(cert + '/meta.json'))
d, k = meta['d'], meta['k']
g = json.load(open(gfile)); assert g['d'] == d
Cstr = {tuple(int(t) for t in kk.split(',')): v for kk, v in g['C'].items()}
Cf = {kk: float(v) for kk, v in Cstr.items()}
z = 1.0 / (2 * d - 1)
lw = LoopW(d, z, Cf, g['N'])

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

ids = list(range(len(states)))
if samp != 'all':
    # stratified sample: by window length (m) and by state index range
    rng = np.random.default_rng(seed)
    n = int(samp)
    bym = {}
    for i in ids: bym.setdefault(len(states[i]), []).append(i)
    pick = set()
    for m, lst in bym.items():
        if len(lst) <= 20: pick.update(lst)          # all short-window states incl. root
    rest = n - len(pick)
    full = [i for i in bym.get(k, []) if i not in pick]
    # stratify across index range of full-length states
    strata = np.array_split(np.array(full), 20)
    for st in strata:
        pick.update(rng.choice(st, size=min(len(st), rest // 20 + 1), replace=False).tolist())
    for m, lst in bym.items():
        if m != k and len(lst) > 20:
            pick.update(rng.choice(lst, size=min(len(lst), max(50, rest // 10)), replace=False).tolist())
    ids = sorted(pick)
print('d', d, 'k', k, 'states checked', len(ids), 'of', len(states))

t0 = time.time()
bym = {}
for i in ids: bym.setdefault(len(states[i]), []).append(i)
Bt = max(8, 3000 // (2 * d * k) )
Bt = {4: 48, 5: 32, 6: 20}.get(d, 32)
minrel = (np.inf, None); minrel1 = (np.inf, None); npairs = 0; nbad = 0
mine_all = {}
for m, lst in sorted(bym.items()):
    for j in range(0, len(lst), Bt):
        chunk = lst[j:j + Bt]
        A = np.array([sites(states[i]) for i in chunk], dtype=np.int64).reshape(len(chunk), m, d)
        W = lw.weights_batch(A)
        for r, i in enumerate(chunk):
            for e, up in stored[i]:
                mine = W[r, didx[e]]
                mine_all[(i, e)] = mine
                rel = (up - mine) / mine
                rel1 = (up - mine) / (mine - 1)
                npairs += 1
                if rel < 0: nbad += 1
                if rel < minrel[0]: minrel = (rel, (i, e, up, mine))
                if rel1 < minrel1[0]: minrel1 = (rel1, (i, e))
print('pairs compared', npairs, 'stored < mine:', nbad, 'time %.1fs' % (time.time() - t0))
print('min relative margin (up-w)/w = %.3e at state %s step %s  stored %r  mine %r' % (minrel[0], minrel[1][0], minrel[1][1], minrel[1][2], minrel[1][3]))
print('min margin relative to (w-1): %.3e' % minrel1[0])
rels = np.array([(dict(stored[i])[e] - v) / v for (i, e), v in mine_all.items()])
print('relative margin quantiles [min,1%%,50%%,max]: %.3e %.3e %.3e %.3e' % (rels.min(), np.quantile(rels, .01), np.median(rels), rels.max()))

if nmp:
    import mpmath
    mpmath.mp.dps = 40
    zm = mpmath.mpf(1) / (2 * d - 1)
    Km = zm / ((1 - zm ** 2) * (1 + (2 * d - 1) * zm ** 2))
    Cm = {kk: mpmath.mpf(v) for kk, v in Cstr.items()}
    def Cx(x): return Cm[tuple(sorted((abs(t) for t in x), reverse=True))]
    def G(a, b, x):
        Da, Db = dirs[a], dirs[b]
        loc = mpmath.mpf(0)
        if a == b and all(t == 0 for t in x): loc += 1
        if b == (a ^ 1) and tuple(x) == Db: loc -= zm
        loc /= (1 - zm ** 2)
        sub = lambda u, v: [p - q for p, q in zip(u, v)]
        add = lambda u, v: [p + q for p, q in zip(u, v)]
        return loc + Km * (Cx(sub(x, Db)) - zm * Cx(x) - zm * Cx(add(sub(x, Db), Da)) + zm ** 2 * Cx(add(x, Da)))
    rng2 = np.random.default_rng(seed + 7)
    full = [i for i in ids if len(states[i]) == k]
    worst = 0; worstm = np.inf
    for i in rng2.choice(full, size=min(nmp, len(full)), replace=False):
        A = sites(states[i]); Aset = set(map(tuple, A))
        Kl = [(y, gm) for y in A for gm in range(2 * d)]
        M = mpmath.matrix(len(Kl), len(Kl))
        for p_, (y, gm) in enumerate(Kl):
            for q_, (y2, gm2) in enumerate(Kl):
                M[p_, q_] = G(gm, gm2, [u - v for u, v in zip(y2, y)])
        V = mpmath.matrix(len(Kl), 2 * d)
        for p_, (y, gm) in enumerate(Kl):
            for a in range(2 * d):
                V[p_, a] = G(gm, a, [-u for u in y])
        X = mpmath.inverse(M) * V
        H = {}
        for c in range(2 * d):
            if dirs[c] in Aset: continue
            for a in range(2 * d):
                s = G(c, a, [-t for t in dirs[c]])
                for p_, (y, gm) in enumerate(Kl):
                    s -= G(c, gm, [u - v for u, v in zip(y, dirs[c])]) * X[p_, a]
                H[(c, a)] = s
        for e, up in stored[i]:
            b = didx[e]
            w = 1 + zm * sum(v for (c, a), v in H.items() if a != (b ^ 1))
            fl = mine_all[(i, e)]
            worst = max(worst, abs(fl - w) / w)
            worstm = min(worstm, (mpmath.mpf(up) - w) / w)
    print('mp spot-check (%d full-window states, dps 40): max |float64 - mp|/w = %.3e ; min stored margin vs mp = %.3e' % (min(nmp, len(full)), float(worst), float(worstm)))
