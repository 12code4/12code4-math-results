#!/usr/bin/env python3
"""Independent check of the recency-frame kill rule on Z^3
(notes/kill-rule-zd.md, sections 2.3, 3 "Trimming", 5).

Written from the spec only, before reading src/pt_kill3r.c / src/pt_kill3.c.

  (i)   brute force: c_n = number of self-avoiding walks from the origin with
        no strict kill (full history), n = 1..N.
  (ii)  lumped suffix automaton (states = B_3-orbits of stored step strings,
        plus a root), trimming parameter K, rejection R1 or R2 (certain kill).
  (iii) every walk of (i) is accepted by the unlumped step function
        (and a_n >= c_n); optionally also random deep walks of T^rho.

Usage:  recency_check.py RULE [-K 10 12] [-N 9] [--deep M LEN] [--nosym]
        RULE = recency | entry24 | "t:S,F2,B2,F3,B3,O/s:S,F2,B2,F3,B3,O,P"

Directions: d in 0..5, axis = d >> 1, sign = d & 1 (0 = +), opposite = d ^ 1.
"""
import sys, time, argparse, random
from functools import lru_cache
from itertools import permutations, product
from collections import Counter
import numpy as np

DELTA = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]
TURN, STRAIGHT = 0, 1

RULES = {
    # class -> rank
    'recency': ({'S': 9, 'F2': 1, 'B2': 3, 'F3': 5, 'B3': 7, 'O': 4},
                {'S': 9, 'F2': 5, 'B2': 7, 'F3': 1, 'B3': 3, 'O': 0, 'P': 0}),
    'entry24': ({'S': 3, 'F2': 0, 'B2': 1, 'F3': 2, 'B3': 2, 'O': 2},
                {'S': 1, 'F2': 0, 'B2': 0, 'F3': 0, 'B3': 0, 'O': 0, 'P': 0}),
}
RT = RS = None


def set_rule(name):
    global RT, RS
    if name in RULES:
        RT, RS = RULES[name]
    else:
        t, s = name.split('/')
        tv = [int(x) for x in t.split(':')[1].split(',')]
        sv = [int(x) for x in s.split(':')[1].split(',')]
        RT = dict(zip(['S', 'F2', 'B2', 'F3', 'B3', 'O'], tv))
        RS = dict(zip(['S', 'F2', 'B2', 'F3', 'B3', 'O', 'P'], sv))
    rank.cache_clear()
    certain.cache_clear()


# ---------------------------------------------------------------- the rule
def cls(lst, x):
    """class of the non-back direction x for the recency list lst = (d_1, d_2, ..)"""
    if x == lst[0]:
        return 'S'
    assert x != lst[0] ^ 1, "rank of the back direction requested"
    for k in range(1, len(lst)):
        if x == lst[k]:
            return 'F%d' % (k + 1)
        if x == lst[k] ^ 1:
            return 'B%d' % (k + 1)
    return 'P' if len(lst) == 1 else 'O'


@lru_cache(maxsize=None)
def rank(lst, flag, x):
    c = cls(lst, x)
    if flag == TURN:
        assert len(lst) >= 2
        return RT[c]
    return RS[c]


def push(lst, a):
    """recency list after a further step a"""
    return (a,) + tuple(d for d in lst if d >> 1 != a >> 1)


def recency(steps):
    lst = ()
    for a in steps:
        lst = push(lst, a)
    return lst


# ---------------------------------------------------------------- R2
J1 = 2   # flag mode "j = 1: previous step unknown"


@lru_cache(maxsize=None)
def contexts(base, mode):
    """all (list, flag) of histories ending with stored steps t_1..t_j whose
    recency list is base; mode = TURN/STRAIGHT (j >= 2) or J1."""
    seen = {d >> 1 for d in base}
    unseen = [ax for ax in range(3) if ax not in seen]
    out = []
    for m in range(len(unseen) + 1):
        for axes in permutations(unseen, m):
            for signs in product((0, 1), repeat=m):
                lst = base + tuple(2 * ax + sg for ax, sg in zip(axes, signs))
                if mode == J1:
                    out.append((lst, STRAIGHT))      # previous step absent or = a
                    if m >= 1:
                        out.append((lst, TURN))      # previous step = first new entry
                else:
                    out.append((lst, mode))
    return tuple(out)


@lru_cache(maxsize=None)
def certain(base, mode, b, c):
    """strict kill rank(b) < rank(c) holds in every compatible context"""
    return all(rank(lst, fl, b) < rank(lst, fl, c) for lst, fl in contexts(base, mode))


# ---------------------------------------------------------------- suffix automaton step
def step_fn(steps, e, K):
    """Unlumped step function.  steps = stored step tuple (nonempty).
    Returns None if (R1 or R2) rejects e, else the trimmed stored tuple."""
    L = len(steps)
    x = y = z = 0
    verts = [(0, 0, 0)]
    idx = {(0, 0, 0): 0}
    for k, d in enumerate(steps):
        dx, dy, dz = DELTA[d]
        x += dx; y += dy; z += dz
        if (x, y, z) in idx:
            raise AssertionError("stored string not self-avoiding")
        idx[(x, y, z)] = k + 1
        verts.append((x, y, z))
    dx, dy, dz = DELTA[e]
    ux, uy, uz = x + dx, y + dy, z + dz
    if (ux, uy, uz) in idx:                       # R1
        return None
    lists = None
    for c in range(6):                            # c = direction from u_j to u
        cx, cy, cz = DELTA[c]
        j = idx.get((ux - cx, uy - cy, uz - cz))
        if j is None or j < 1 or j > L - 1:
            continue
        if lists is None:                         # recency lists of t_1..t_j, j = 1..L
            lists = [()]
            for d in steps:
                lists.append(push(lists[-1], d))
        b = steps[j]                              # t_{j+1}
        if j == 1:
            mode = J1
        else:
            mode = TURN if (steps[j - 2] >> 1) != (steps[j - 1] >> 1) else STRAIGHT
        if certain(lists[j], mode, b, c):         # R2
            return None
    # trimming: k* = min{k <= L : (L+1-k) + |u - u_k|_1 <= K}
    n = L + 1
    for k in range(n):
        vx, vy, vz = verts[k]
        if (n - k) + abs(ux - vx) + abs(uy - vy) + abs(uz - vz) <= K:
            break
    return steps[k:] + (e,)


def canon(steps):
    """canonical representative of the B_3-orbit: axes renamed in order of
    first use, first use positive (computed here independently; cross-checked
    against the minimum over all 48 images in selftest())."""
    amap = {}
    out = []
    for d in steps:
        ax = d >> 1
        if ax not in amap:
            amap[ax] = (len(amap), d & 1)
        na, flip = amap[ax]
        out.append(2 * na + ((d & 1) ^ flip))
    return tuple(out)


B3 = []
for perm in permutations(range(3)):
    for signs in product((0, 1), repeat=3):
        B3.append(tuple(2 * perm[d >> 1] + ((d & 1) ^ signs[d >> 1]) for d in range(6)))


def selftest(K):
    rnd = random.Random(1)
    # canon is a complete orbit invariant; step_fn is B_3-equivariant
    for _ in range(3000):
        L = rnd.randint(1, 7)
        s = tuple(rnd.randrange(6) for _ in range(L))
        imgs = {tuple(g[d] for d in s) for g in B3}
        assert len({canon(t) for t in imgs}) == 1 and canon(s) in imgs
        try:
            r = [step_fn(s, e, K) for e in range(6)]
        except AssertionError:
            continue
        g = rnd.choice(B3)
        gs = tuple(g[d] for d in s)
        for e in range(6):
            r2 = step_fn(gs, g[e], K)
            assert (r[e] is None) == (r2 is None)
            if r[e] is not None:
                assert tuple(g[d] for d in r[e]) == r2


def build(K, verbose=True):
    t0 = time.time()
    root_targets = [canon((e,)) for e in range(6)]
    ids = {root_targets[0]: 1}
    states = [None, root_targets[0]]              # 0 = root
    src = [0] * 6
    dst = [1] * 6
    assert all(t == root_targets[0] for t in root_targets)
    outdeg = [6]
    i = 1
    while i < len(states):
        s = states[i]
        deg = 0
        for e in range(6):
            t = step_fn(s, e, K)
            if t is None:
                continue
            t = canon(t)
            j = ids.get(t)
            if j is None:
                j = len(states)
                ids[t] = j
                states.append(t)
            src.append(i); dst.append(j)
            deg += 1
        outdeg.append(deg)
        i += 1
    N = len(states)
    src = np.array(src, dtype=np.int64)
    dst = np.array(dst, dtype=np.int64)
    key = src * N + dst
    ukey, mult = np.unique(key, return_counts=True)
    usrc, udst = ukey // N, ukey % N
    # walk counts
    v = np.zeros(N, dtype=np.int64); v[0] = 1
    a = []
    for n in range(1, K + 1):
        v2 = np.zeros(N, dtype=np.int64)
        np.add.at(v2, udst, v[usrc] * mult)          # exact int64
        v = v2
        a.append(int(v.sum()))
    assert max(a) < 2 ** 62
    # Perron eigenvalue: power iteration on x -> M x, all-ones start
    x = np.ones(N)
    multf = mult.astype(np.float64)
    lam = 0.0
    lo = hi = None
    stable = 0
    for it in range(20000):
        yv = np.bincount(usrc, weights=multf * x[udst], minlength=N)
        nz = x > 0
        r = yv[nz] / x[nz]
        lo, hi = r.min(), r.max()
        lam_new = np.linalg.norm(yv) / np.linalg.norm(x)
        x = yv / yv.max()
        stable = stable + 1 if abs(lam_new - lam) < 1e-14 * lam_new else 0
        lam = lam_new
        if stable >= 20 and it > 100:
            break
    dt = time.time() - t0
    if verbose:
        print(f"  K = {K}")
        print(f"    states (incl. root)        : {N}")
        print(f"    transitions (state,target) : {len(ukey)}")
        print(f"    sum of multiplicities      : {int(mult.sum())}")
        dm = Counter(outdeg)
        print(f"    out-degree multiset        : " + ", ".join(f"{d}:{dm[d]}" for d in sorted(dm)))
        print(f"    max stored length          : {max(len(s) for s in states[1:])}")
        print(f"    a_n, n = 1..{K}            : {a}")
        print(f"    Perron eigenvalue (power it, {it + 1} its): {lam:.10f}   [Collatz-Wielandt on support: {lo:.6f} .. {hi:.6f}]")
        print(f"    time                       : {dt:.1f} s")
        sys.stdout.flush()
    return dict(N=N, a=a, lam=lam, usrc=usrc, udst=udst, mult=mult, outdeg=outdeg)


# ---------------------------------------------------------------- brute force
def brute(N, Ks, sym=True, deep=None):
    """DFS over T^rho with the full history.  With sym the first step is fixed
    to +e_1 and counts are multiplied by 6.  Along the DFS the unlumped stored
    string for each K in Ks is carried and soundness is asserted (iii)."""
    counts = [0] * (N + 1)
    checked = [0]
    verts = [(0, 0, 0)]
    idx = {(0, 0, 0): 0}
    steps = []
    ctx = [None]            # ctx[i] = (recency list, flag) at v_i, i >= 1

    def killed(u, n):
        """would v_n = u create a strict kill (i, n), 1 <= i <= n-2 ?"""
        ux, uy, uz = u
        for c in range(6):
            cx, cy, cz = DELTA[c]
            i = idx.get((ux - cx, uy - cy, uz - cz))
            if i is None or i < 1 or i > n - 2:
                continue
            lst, fl = ctx[i]
            if rank(lst, fl, steps[i]) < rank(lst, fl, c):
                return True
        return False

    def rec(n, stored):
        # walk has n steps and lies in T^rho
        counts[n] += 1
        if n == N:
            return
        x, y, z = verts[-1]
        for e in (range(6) if (n > 0 or not sym) else (0,)):
            dx, dy, dz = DELTA[e]
            u = (x + dx, y + dy, z + dz)
            ok = u not in idx and not killed(u, n + 1)
            if n == 0:
                new_stored = [(e,)] * len(Ks)
            else:
                new_stored = [step_fn(st, e, K) for st, K in zip(stored, Ks)]
            if not ok:
                continue
            for st in new_stored:
                assert st is not None, ("UNSOUND rejection", tuple(steps), e)
                assert tuple(steps[n + 1 - len(st):]) + (e,) == st or tuple(steps + [e])[-len(st):] == st
            checked[0] += len(Ks)
            lst = push(ctx[n][0], e) if n >= 1 else (e,)
            fl = TURN if (n >= 1 and (steps[-1] >> 1) != (e >> 1)) else STRAIGHT
            verts.append(u); idx[u] = n + 1; steps.append(e); ctx.append((lst, fl))
            rec(n + 1, new_stored)
            verts.pop(); del idx[u]; steps.pop(); ctx.pop()

    rec(0, None)
    f = 6 if sym else 1
    return [c * f for c in counts[1:]], checked[0]


def deep_walks(M, LEN, Ks, seed=7):
    """M random walks of T^rho of length up to LEN (uniform random child at
    each node, stop at dead ends); soundness asserted for every child of
    every node visited (not only the chosen one)."""
    rnd = random.Random(seed)
    tot = 0
    longest = 0
    for _ in range(M):
        verts = [(0, 0, 0)]; idx = {(0, 0, 0): 0}; steps = []; ctx = [None]
        stored = None
        for n in range(LEN):
            x, y, z = verts[-1]
            kids = []
            for e in range(6):
                dx, dy, dz = DELTA[e]
                u = (x + dx, y + dy, z + dz)
                if u in idx:
                    continue
                dead = False
                for c in range(6):
                    cx, cy, cz = DELTA[c]
                    i = idx.get((u[0] - cx, u[1] - cy, u[2] - cz))
                    if i is None or i < 1 or i > n - 1:
                        continue
                    lst, fl = ctx[i]
                    if rank(lst, fl, steps[i]) < rank(lst, fl, c):
                        dead = True
                        break
                if dead:
                    continue
                if n == 0:
                    ns = [(e,)] * len(Ks)
                else:
                    ns = [step_fn(st, e, K) for st, K in zip(stored, Ks)]
                    for st in ns:
                        assert st is not None, ("UNSOUND rejection", tuple(steps), e)
                tot += len(Ks)
                kids.append((e, u, ns))
            if not kids:
                break
            e, u, ns = rnd.choice(kids)
            lst = push(ctx[n][0], e) if n >= 1 else (e,)
            fl = TURN if (n >= 1 and (steps[-1] >> 1) != (e >> 1)) else STRAIGHT
            verts.append(u); idx[u] = n + 1; steps.append(e); ctx.append((lst, fl))
            stored = ns
        longest = max(longest, len(steps))
    return tot, longest


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('rule')
    ap.add_argument('-K', type=int, nargs='*', default=[10, 12])
    ap.add_argument('-N', type=int, default=9)
    ap.add_argument('--nosym', action='store_true')
    ap.add_argument('--deep', type=int, nargs=2, default=None, metavar=('M', 'LEN'))
    ap.add_argument('--nobrute', action='store_true')
    ap.add_argument('--noauto', action='store_true')
    args = ap.parse_args()
    set_rule(args.rule)
    sys.setrecursionlimit(10000)
    print(f"rule {args.rule}: turn {RT}  straight {RS}")
    t0 = time.time()
    for K in args.K:
        selftest(K)
    print(f"selftest (canon complete invariant, step_fn equivariant) ok  [{time.time() - t0:.1f} s]")
    c = None
    if not args.nobrute:
        t0 = time.time()
        c, chk = brute(args.N, args.K, sym=not args.nosym)
        print(f"(i)  c_n, n = 1..{args.N} ({'first step fixed, x6' if not args.nosym else 'no symmetry'}): {c}")
        print(f"(iii) soundness asserted for {chk} (walk, child, K) triples, K in {args.K}: ok  [{time.time() - t0:.1f} s]")
        sys.stdout.flush()
    if args.deep:
        t0 = time.time()
        tot, longest = deep_walks(args.deep[0], args.deep[1], args.K)
        print(f"(iii') {args.deep[0]} random walks of T^rho up to length {args.deep[1]} (longest {longest}): "
              f"{tot} (child, K) checks ok  [{time.time() - t0:.1f} s]")
        sys.stdout.flush()
    if not args.noauto:
        print("(ii) lumped suffix automaton")
        for K in args.K:
            r = build(K)
            if c is not None:
                m = min(len(c), len(r['a']))
                assert all(r['a'][n] >= c[n] for n in range(m)), "a_n < c_n"
                print(f"    a_n - c_n, n = 1..{m}       : {[r['a'][n] - c[n] for n in range(m)]}")
                sys.stdout.flush()


if __name__ == '__main__':
    main()
