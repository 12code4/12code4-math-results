#!/usr/bin/env python3
"""Planner for progB: builds the layer graph, searches an edge order with small
intermediate state, and (if needed) picks split sets A (a-bits fixed per run) and
B (b-bits fixed per run) so that one run fits in the memory budget.

usage: plan.py dim a b c [d e f] --out plan.txt [--budget-gb 9] [--iters N] [--seed s]
"""
import sys, math, random, argparse, itertools

def fdiv(x, y): return x // y

def site_of(p, L, dim):
    if dim == 3:
        a, b, c, d, e, f = L
        x, y, z = p
        q = z // f; x -= q*d; y -= q*e; z -= q*f
        q = y // c; x -= q*b; y -= q*c
        q = x // a; x -= q*a
        return x + a*(y + c*z)
    a, b, c = L
    x, y = p
    q = y // c; x -= q*b; y -= q*c
    q = x // a; x -= q*a
    return x + a*y

def graph(L, dim):
    if dim == 3:
        a, b, c, d, e, f = L; n = a*c*f
        pts = [(x, y, z) for z in range(f) for y in range(c) for x in range(a)]
    else:
        a, b, c = L; n = a*c
        pts = [(x, y) for y in range(c) for x in range(a)]
    E = []
    for p in pts:
        s = site_of(p, L, dim)
        for i in range(dim):
            q = tuple(p[j] + (1 if j == i else 0) for j in range(dim))
            t = site_of(q, L, dim)
            if t == s: raise SystemExit("loop edge")
            E.append((s, t))
    return n, E

def lohi(r, dim, amin=0, amax=1, bmin=0, bmax=1):
    lo = max(amin, dim + bmin - (2*dim - r))
    hi = min(amax + r, dim + bmax)
    return lo, hi

def radix(r, dim, fa=None, fb=None):
    amin, amax = (0, 1) if fa is None else (fa, fa)
    bmin, bmax = (0, 1) if fb is None else (fb, fb)
    lo, hi = lohi(r, dim, amin, amax, bmin, bmax)
    return hi - lo + 1

def profile(n, order, dim, A=(), B=()):
    """exact per-run sizes (elements) at each step, worst case over fixed values"""
    A = set(A); B = set(B)
    def rad(s, r):
        if s in A:
            return max(radix(r, dim, fa=0, fb=(0 if s in B else None)), radix(r, dim, fa=1, fb=(0 if s in B else None)))
        if s in B: return radix(r, dim, fb=0)
        return radix(r, dim)
    r = [0]*n
    size = 1
    for s in range(n): size *= rad(s, 0)
    sizes = [size]; pairs = []
    for (u, v) in order:
        old = size
        size //= rad(u, r[u]); r[u] += 1; size *= rad(u, r[u])
        size //= rad(v, r[v]); r[v] += 1; size *= rad(v, r[v])
        sizes.append(size); pairs.append(old + size)
    return sizes, pairs

def logcost(n, order, dim):
    lr = [math.log2(radix(r, dim)) for r in range(2*dim + 1)]
    r = [0]*n; lg = float(n); best = 0.0; work = 0.0
    for (u, v) in order:
        old = lg
        lg += lr[r[u]+1] - lr[r[u]]; r[u] += 1
        lg += lr[r[v]+1] - lr[r[v]]; r[v] += 1
        pk = max(old, lg) + math.log2(1 + 2**(-abs(old - lg)))
        best = max(best, pk); work += 2**(lg - n)
    return best, work

def greedy(n, E, dim, rng):
    lr = [math.log2(radix(r, dim)) for r in range(2*dim + 1)]
    rem = list(E); r = [0]*n; order = []
    while rem:
        def key(e):
            u, v = e
            c = lr[r[u]+1] - lr[r[u]] + lr[r[v]+1] - lr[r[v]]
            return (round(c, 9), -(r[u] + r[v]), rng.random())
        e = min(rem, key=key); rem.remove(e); order.append(e)
        r[e[0]] += 1; r[e[1]] += 1
    return order

def anneal(n, order, dim, iters, rng):
    cur = list(order); cc = logcost(n, cur, dim); best = (cc, list(cur))
    T0 = 0.5
    for it in range(iters):
        T = T0 * (1 - it/iters) + 1e-3
        i, j = rng.randrange(len(cur)), rng.randrange(len(cur))
        if i == j: continue
        new = list(cur)
        if rng.random() < 0.5:
            new[i], new[j] = new[j], new[i]
        else:
            e = new.pop(i); new.insert(j, e)
        nc = logcost(n, new, dim)
        d = (nc[0] - cc[0]) + 0.05*(math.log2(nc[1]) - math.log2(cc[1]))
        if d <= 0 or rng.random() < math.exp(-d/T):
            cur, cc = new, nc
            if cc < best[0]: best = (cc, list(cur))
    return best[1]

def choose_split(n, order, dim, budget_elems, force=None):
    # first-touch order and finish order
    first = {}; fin = {}; r = [0]*n
    for t, (u, v) in enumerate(order):
        for w in (u, v):
            if r[w] == 0: first[w] = t
            r[w] += 1
            if r[w] == 2*dim: fin[w] = t
    late = sorted(range(n), key=lambda s: -first[s])
    early = sorted(range(n), key=lambda s: fin[s])
    best = None
    rng_a = range(0, 9) if force is None else [force[0]]
    rng_b = range(0, 9) if force is None else [force[1]]
    for ka in rng_a:
        for kb in rng_b:
            A = late[:ka]; B = [s for s in early if s not in A][:kb]
            sizes, pairs = profile(n, order, dim, A, B)
            pk = max(pairs + [sizes[0]])
            work = (2**(ka+kb)) * sum(sizes)
            if pk <= budget_elems:
                if best is None or work < best[0]: best = (work, A, B, pk)
    return best

def split_work(n, order, dim, budget, combos):
    first = {}; fin = {}; r = [0]*n
    for t, (u, v) in enumerate(order):
        for w in (u, v):
            if r[w] == 0: first[w] = t
            r[w] += 1
            if r[w] == 2*dim: fin[w] = t
    late = sorted(range(n), key=lambda s: -first[s]); early = sorted(range(n), key=lambda s: fin[s])
    best = float("inf")
    for ka, kb in combos:
        A = late[:ka]; B = [s for s in early if s not in A][:kb]
        sizes, pairs = profile(n, order, dim, A, B)
        if max(pairs) > budget: continue
        best = min(best, 2**(ka+kb) * sum(sizes))
    return best

def anneal_split(n, order, dim, budget, iters, rng):
    """anneal the edge order on the total work of the best split that fits the budget"""
    combos = [(x, y) for x in range(9) for y in range(9)]
    cur = list(order); cc = split_work(n, cur, dim, budget, combos); best = (cc, list(cur))
    for it in range(iters):
        T = 0.3*(1 - it/iters) + 1e-3
        new = list(cur); i, j = rng.randrange(len(cur)), rng.randrange(len(cur))
        if rng.random() < 0.5: new[i], new[j] = new[j], new[i]
        else: e = new.pop(i); new.insert(j, e)
        nc = split_work(n, new, dim, budget, combos)
        if nc <= cc or (nc < float("inf") and cc < float("inf") and rng.random() < math.exp(-(math.log2(nc) - math.log2(cc))/T)):
            cur, cc = new, nc
            if cc < best[0]: best = (cc, list(cur))
    return best[1]

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dim", type=int); ap.add_argument("L", type=int, nargs="+")
    ap.add_argument("--out", required=True)
    ap.add_argument("--budget-gb", type=float, default=9.0)
    ap.add_argument("--iters", type=int, default=20000)
    ap.add_argument("--seeds", type=int, default=4)
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--split", type=int, nargs=2, default=None, help="force |A| |B|")
    ap.add_argument("--split-iters", type=int, default=15000, help="split-aware annealing iterations per restart (used only if work is large)")
    ap.add_argument("--split-restarts", type=int, default=3)
    a = ap.parse_args()
    L = tuple(a.L); dim = a.dim
    n, E = graph(L, dim)
    rng = random.Random(a.seed)
    cands = []
    for s in range(a.seeds):
        o = greedy(n, E, dim, rng)
        o = anneal(n, o, dim, a.iters, rng)
        cands.append((logcost(n, o, dim), o))
    cands.sort(key=lambda x: x[0])
    (pk, work), order = cands[0]
    budget = int(a.budget_gb * 2**30 / 8)
    if a.split:
        sp = choose_split(n, order, dim, 10**30, force=tuple(a.split))
    else:
        sp = choose_split(n, order, dim, budget)
        if sp is None or sp[0] > 2e11:
            for k in range(a.split_restarts):
                o2 = anneal_split(n, order, dim, budget, a.split_iters, random.Random(a.seed*1000 + k))
                sp2 = choose_split(n, o2, dim, budget)
                if sp2 is not None and (sp is None or sp2[0] < sp[0]): sp, order = sp2, o2
    if sp is None: raise SystemExit("no split within budget")
    work_e, A, B, pke = sp
    with open(a.out, "w") as F:
        F.write(f"{dim}\n{' '.join(map(str, L))}\n{n} {len(order)}\n")
        for u, v in order: F.write(f"{u} {v}\n")
        F.write(f"A {len(A)} {' '.join(map(str, A))}\n")
        F.write(f"B {len(B)} {' '.join(map(str, B))}\n")
    print(f"n={n} unsplit_peak_log2={pk:.3f} runs={2**(len(A)+len(B))} A={A} B={B} "
          f"peak_run_elems={pke} ({pke*8/2**30:.2f} GiB) work_elems={work_e:.3e}")

if __name__ == "__main__":
    main()
