import json, sys, time
from fractions import Fraction as Fr
from collections import defaultdict
import numpy as np

def dirs_order(d, kind):
    # direction = (axis, sign); index into list
    if kind == 'A':   # e1,-e1,e2,-e2,...
        L = [(a, s) for a in range(d) for s in (1, -1)]
    else:             # e1..ed,-e1..-ed
        L = [(a, 1) for a in range(d)] + [(a, -1) for a in range(d)]
    return L

def setup(d, kind):
    L = dirs_order(d, kind); n = 2*d
    idx = {v: i for i, v in enumerate(L)}
    neg = [idx[(a, -s)] for (a, s) in L]
    perp = [[L[i][0] != L[j][0] for j in range(n)] for i in range(n)]
    return L, n, neg, perp

def slotset(n, neg, perp, e, f, earlier):
    """geometric slot set of v=p+e; f = direction of p (None if p root);
    earlier = set of direction indices of earlier-processed siblings."""
    S = set(range(n))
    S.discard(neg[e])                       # (i) parent
    if f is not None and f != e:            # (ii) turn corner v - f
        S.discard(neg[f])
    for h in earlier:                       # (iii) earlier perpendicular siblings
        if perp[e][h]:
            S.discard(h)
    return frozenset(S)

def reachable(d, kind):
    L, n, neg, perp = setup(d, kind)
    seen = set(); stack = []
    # root children: root slots = all 2d directions, processed in order
    for e in range(n):
        before = list(range(e))
        for mask in range(1 << len(before)):
            E = [before[i] for i in range(len(before)) if mask >> i & 1]
            st = (e, slotset(n, neg, perp, e, None, E))
            if st not in seen: seen.add(st); stack.append(st)
    while stack:
        f, S = stack.pop()
        Sl = sorted(S)
        for k, e in enumerate(Sl):
            before = Sl[:k]
            for mask in range(1 << len(before)):
                E = [before[i] for i in range(len(before)) if mask >> i & 1]
                st = (e, slotset(n, neg, perp, e, f, E))
                if st not in seen: seen.add(st); stack.append(st)
    return seen, (L, n, neg, perp)

def child_table(state, geo):
    """count[(j,t)] = #subsets C of S with |C|=j and sum_{c in C}|S(c)| = t,
    S(c) computed geometrically (child direction c, parent direction e,
    earlier siblings = elements of C before c in processing order)."""
    L, n, neg, perp = geo
    e, S = state
    Sl = sorted(S); k = len(Sl)
    cnt = defaultdict(int)
    for mask in range(1 << k):
        C = [Sl[i] for i in range(k) if mask >> i & 1]
        t = 0
        for i, c in enumerate(C):
            t += len(slotset(n, neg, perp, c, e, C[:i]))
        cnt[(len(C), t)] += 1
    return tuple(sorted(cnt.items()))

def check(cert, kind, want_tight=5):
    d = cert['d']; q = Fr(cert['q']); B = Fr(cert['B']); x = Fr(cert['x'])
    t0 = time.time()
    states, geo = reachable(d, kind)
    t1 = time.time()
    tabs = defaultdict(list)
    for st in states:
        tabs[(len(st[1]), child_table(st, geo))].append(st)
    t2 = time.time()
    qp = [Fr(1)]
    for _ in range(200): qp.append(qp[-1]*q)
    Bp = [Fr(1)]
    for _ in range(40): Bp.append(Bp[-1]*B)
    res = []
    ok = True
    for (s, tab), sts in tabs.items():
        lhs = x*sum(c*Bp[j]*qp[t] for (j, t), c in tab)
        rhs = B*qp[s]
        r = lhs/rhs
        if r > 1: ok = False
        res.append((r, s, sts))
    res.sort(key=lambda z: -z[0])
    L, n, neg, perp = geo
    def desc(st):
        e, S = st
        return f"dir={L[e]} |S|={len(S)} S={[L[i] for i in sorted(S)]}"
    print(f"d={d} order={kind}: reachable states={len(states)}, distinct tables={len(tabs)}, "
          f"ok={ok}, max LHS/RHS={float(res[0][0]):.13f}, exact<=1: {res[0][0] <= 1}, "
          f"time enum={t1-t0:.1f}s tables={t2-t1:.1f}s total={time.time()-t0:.1f}s")
    for r, s, sts in res[:want_tight]:
        print(f"   ratio={float(r):.13f} |S|={s} #states={len(sts)} e.g. {desc(sts[0])}")
    # check 1/x vs stated bound
    print("   1/x =", float(1/x), " bound_1_over_x =", cert['bound_1_over_x'], " ok:", Fr(cert['bound_1_over_x']) >= 1/x)
    return ok, res, geo

if __name__ == '__main__':
    certs = json.load(open(sys.argv[1]))
    ds = [int(a) for a in sys.argv[2].split(',')]
    kinds = sys.argv[3].split(',')
    for c in certs:
        if c['d'] in ds:
            for k in kinds:
                check(c, k)
            sys.stdout.flush()
