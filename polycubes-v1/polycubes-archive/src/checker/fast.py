# Same geometry as check.py, bitmask implementation (cross-checked against check.py on d=2..4).
import json, sys, time
from fractions import Fraction as Fr
from collections import defaultdict
from check import dirs_order

def geo(d, kind):
    L = dirs_order(d, kind); n = 2*d
    idx = {v: i for i, v in enumerate(L)}
    neg = [idx[(a, -s)] for (a, s) in L]
    perpm = [sum(1 << j for j in range(n) if L[j][0] != L[i][0]) for i in range(n)]
    return L, n, neg, perpm

def slot(n, neg, perpm, e, f, earliermask):
    S = (1 << n) - 1
    S &= ~(1 << neg[e])
    if f is not None and f != e: S &= ~(1 << neg[f])
    S &= ~(earliermask & perpm[e])
    return S

def reachable(d, kind):
    L, n, neg, perpm = g = geo(d, kind)
    seen = set(); stack = []
    def expand(f, Smask):
        Sl = [i for i in range(n) if Smask >> i & 1]
        for k, e in enumerate(Sl):
            before = Sl[:k]
            for m in range(1 << k):
                E = 0
                for i in range(k):
                    if m >> i & 1: E |= 1 << before[i]
                st = (e, slot(n, neg, perpm, e, f, E))
                if st not in seen: seen.add(st); stack.append(st)
    expand(None, (1 << n) - 1)   # root: all 2d slots, children straight
    while stack: expand(*stack.pop())
    return seen, g

def table(st, g):
    L, n, neg, perpm = g
    e, S = st
    Sl = [i for i in range(n) if S >> i & 1]; k = len(Sl)
    cnt = defaultdict(int)
    for m in range(1 << k):
        t = 0; E = 0; j = 0
        for i in range(k):
            if m >> i & 1:
                c = Sl[i]
                t += bin(slot(n, neg, perpm, c, e, E)).count('1')
                E |= 1 << c; j += 1
        cnt[(j, t)] += 1
    return tuple(sorted(cnt.items()))

def run(cert, kind):
    d = cert['d']; q = Fr(cert['q']); B = Fr(cert['B']); x = Fr(cert['x'])
    t0 = time.time()
    states, g = reachable(d, kind)
    tabs = defaultdict(list)
    cache = {}
    for st in states:
        tabs[(bin(st[1]).count('1'), table(st, g))].append(st)
    qp = [Fr(1)]
    for _ in range(200): qp.append(qp[-1]*q)
    worst = None; allok = True; out = []
    for (s, tab), sts in tabs.items():
        lhs = x*sum(c*B**j*qp[t] for (j, t), c in tab)
        r = lhs/(B*qp[s]); allok &= (r <= 1)
        out.append((r, s, len(sts), sts[0]))
    out.sort(key=lambda z: -z[0])
    L = g[0]
    print(f"d={d} order={kind}: states={len(states)} tables={len(tabs)} ok={allok} "
          f"max ratio={float(out[0][0]):.13f} 1/x={float(1/x):.7f} <= {cert['bound_1_over_x']}: {Fr(cert['bound_1_over_x'])>=1/x} time={time.time()-t0:.1f}s")
    for r, s, ns, st in out[:4]:
        e, S = st
        print(f"   ratio={float(r):.13f} |S|={s} #states={ns} e.g. dir={L[e]} S={[L[i] for i in range(len(L)) if S>>i&1]}")
    sys.stdout.flush()
    return out

if __name__ == '__main__':
    certs = json.load(open(sys.argv[1]))
    ds = [int(a) for a in sys.argv[2].split(',')]
    for c in certs:
        if c['d'] in ds:
            for k in sys.argv[3].split(','): run(c, k)
