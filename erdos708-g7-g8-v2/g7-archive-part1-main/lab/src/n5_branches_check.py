"""Erdős #708, n = 5: finite checks for the branches R1-R5 of notes/n5-upper-opus.md.
Used in notes/n5-branches-opus.md.  All checks are x-independent.

Packability = Lemma W of notes/n4-theory-opus.md (`pk` = n4_certify.packable, exact):
G packable at (r, k) iff G | q_1..q_s p_1..p_m, s + m <= k, q_i <= M/(r+i) in some
order, p_j primes with p_j^2 > M.

Modes
  --t3p      Lemma T3' : G(x,y,z) at (3,3) for all distinct x,y,z in (M/3, M], 12 <= M <= 120.
  --m21      the only T3' failure with 21 <= M <= 23, {9,12,18}: exact residual in every
             incidence context (|R| = 3 at (3,3), |R| = 2 at (2,4)).
  --pl3      pair classes at (3,3), 12 <= M <= 140: gcd(a,b)*gcd(c,d) over four distinct
             a,b,c,d in (M/2,M] (covers (2,2,0), P1-P4) and class P5:
             gcd(a,2x)*gcd(b,x), x in (M/4,M/3], a,b in (M/2,M] minus {2x}.
  --gain     symbolic check of the gain hypothesis of Lemma PL3 (profiles P0-P4).
  --c2plus   Lemma C2+ : G(X) at (2,4) for every 4-set X in (M/2,M]: all 4-subsets for
             M <= 40, all 4-subsets containing M for 41 <= M <= 220.
  --r3p      R3' class : G(a,b,c)*d at (2,4), a,b,c in (M/2,M], d in (M/3,M/2],
             d | lcm(a,b,c), 2d not in {a,b,c}, 12 <= M <= 220.
  --abstract the abstract Tops lemmas (SC, half, R3'-core) for M >= 221 (atom-class search).
  --abstract2 independent two-phase re-search of the same three abstract lemmas.
  --sanity   real core sets satisfy the abstract constraints (SC/half 221<=M<=260, R3' 221<=M<=224;
             a one-off wider run is recorded in the note).
  --r5sc N   self-covering 5-sets in (M/2,M] containing M, 40 <= M <= N: plain (1,5) and
             Tops >= (2,3,4,5,6); failures are classified (K4-e or not).
  --quick    smoke test.
Reference timings (owner's PC, Python 3.13, 2026-10-14): see the note, section 9.
"""
import itertools
import math
import os
import sys
import time
from functools import lru_cache

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from n4_certify import packable as _packable  # noqa: E402


@lru_cache(maxsize=None)
def pk(G, M, r, k):
    return _packable(G, M, r, k)


def G(X):
    return math.prod(X) // math.lcm(*X)


def fac(n):
    d, p = {}, 2
    while p * p <= n:
        while n % p == 0:
            d[p] = d.get(p, 0) + 1
            n //= p
        p += 1
    if n > 1:
        d[n] = d.get(n, 0) + 1
    return d


def vp(n, p):
    k = 0
    while n % p == 0:
        n //= p
        k += 1
    return k


# ------------------------------------------------------------------ T3'
def t3p(Mlo=12, Mhi=120):
    fails = {}
    for M in range(Mlo, Mhi + 1):
        for X in itertools.combinations(range(M // 3 + 1, M + 1), 3):
            if not pk(G(X), M, 3, 3):
                fails.setdefault(M, []).append(X)
    print(f"[t3p] T3' at (3,3), all triples in (M/3,M], {Mlo}<=M<={Mhi}: failures {fails}")
    return fails


# ------------------------------------------------------------------ {9,12,18}, 21<=M<=23
def m21():
    """Every context in which T3' is applied to T={9,12,18} at M in {21,22,23}:
    9 is non-singular with exactly the two multiples t, t' in R, 36 | t, t' = t +- 9 odd.
    Elements y, z (the other two) get any nonempty set of targets (size <= number of
    multiples they can have), 12 and 18 any target set containing t; every target must
    be divisible by some element; elements dividing t' must be odd.  Residual exponent
    S_p = e_p - sum_targets v_p(lcm of the elements dividing it) (with 36 | t, 9 | t').
    Check: packable at (|R|, 6-|R|)."""
    bad, n = [], 0
    for M in (21, 22, 23):
        others = [u for u in range(2, M + 1) if u not in (9, 12, 18)]
        for y, z in itertools.combinations(others, 2):
            A = (9, 12, 18, y, z)
            if max(A) != M:
                continue
            P = math.prod(A)
            for r in (2, 3):
                tg = list(range(r))       # 0 = t, 1 = t', 2 = t''
                def opts(a, must=None):
                    mx = M // a + 1        # an element has at most ceil(M/a) multiples
                    out = []
                    for k in range(1, min(mx, r) + 1):
                        for S in itertools.combinations(tg, k):
                            if must is not None and must not in S:
                                continue
                            if 1 in S and a % 2 == 0:
                                continue
                            out.append(S)
                    return out
                for s12 in opts(12, 0):
                    for s18 in opts(18, 0):
                        for sy in opts(y):
                            for sz in opts(z):
                                inc = {9: (0, 1), 12: s12, 18: s18, y: sy, z: sz}
                                if any(all(i not in S for S in inc.values()) for i in tg):
                                    continue
                                n += 1
                                low = []
                                for i in tg:
                                    L = math.lcm(*[a for a, S in inc.items() if i in S])
                                    if i == 0:
                                        L = math.lcm(L, 36)
                                    low.append(L)
                                Q = 1
                                for p, e in fac(P).items():
                                    s = e - sum(vp(L, p) for L in low)
                                    if s > 0:
                                        Q *= p ** s
                                if not pk(Q, M, r, 6 - r):
                                    bad.append((M, A, r, inc, Q))
    print(f"[m21] contexts checked {n}; failures {bad[:5]} (total {len(bad)})")
    return bad


# ------------------------------------------------------------------ pair classes
def pl3(Mlo=12, Mhi=140):
    f220, f5 = {}, {}
    for M in range(Mlo, Mhi + 1):
        H = list(range(M // 2 + 1, M + 1))
        gs = {}
        for a, b in itertools.combinations(H, 2):
            gs.setdefault(math.gcd(a, b), []).append((a, b))
        keys = sorted(gs)
        for i, g1 in enumerate(keys):
            for g2 in keys[i:]:
                if pk(g1 * g2, M, 3, 3):
                    continue
                if any(len({*p, *q}) == 4 for p in gs[g1] for q in gs[g2]):
                    f220.setdefault(M, []).append((g1, g2))
        for x in range(M // 4 + 1, M // 3 + 1):
            y = 2 * x
            for a in H:
                if a == y:
                    continue
                for b in H:
                    if b in (a, y):
                        continue
                    if not pk(math.gcd(a, y) * math.gcd(b, x), M, 3, 3):
                        f5.setdefault(M, []).append((a, b, x))
    print(f"[pl3] (2,2,0)/P1-P4 class at (3,3), {Mlo}<=M<={Mhi}: failures {f220}")
    print(f"[pl3] P5 class at (3,3), {Mlo}<=M<={Mhi}: failures {f5}")
    return f220, f5


# ------------------------------------------------------------------ PL3 gain (symbolic)
def gain():
    """Gain hypothesis of Lemma PL3 in the bad case, profiles P0-P4 of the note (section 3):
    exact S_p = sum_x v_p(x) - sum_t max(floor, max_{x|t} v_p(x)), floor = 1 (R in pZ) or 2
    (R in p^2 Z).  Roles: 'g1'/'g2' elements have v_p = v_p(g_i) (cofactor <= 5 < p), 'free'
    elements arbitrary w.  Checks S_p <= v_p(g1 g2) - 1 in all three cases."""
    profiles = {
        'P0a': [('g1', {1}), ('g1', {1}), ('g2', {2}), ('g2', {2}), ('free', {3, 1})],
        'P0b': [('g1', {1}), ('g1', {1}), ('g2', {2}), ('g2', {2}), ('free', {3, 2})],
        'P1': [('g1', {1}), ('g1', {1}), ('g2', {2}), ('g2', {3}), ('g2', {2, 3})],
        'P2': [('g1', {1}), ('g1', {1}), ('g2', {2}), ('g2', {2}), ('free', {1, 2, 3})],
        'P3': [('g1', {1}), ('g1', {1}), ('g2', {2}), ('g2', {3}), ('g2', {1, 2, 3})],
        'P4': [('g1', {1}), ('g1', {1, 3}), ('g2', {2}), ('g2', {2}), ('g1', {1, 2, 3})],
    }
    bad = []
    for name, prof in profiles.items():
        for case in ('p|g2 only', 'p|g1 only', 'p1=p2'):
            for n, m, w in itertools.product((1, 2), (1, 2), range(4)):
                if case == 'p|g2 only':
                    vals, need, fl = {'g1': 0, 'g2': m, 'free': w}, m - 1, 1
                elif case == 'p|g1 only':
                    vals, need, fl = {'g1': n, 'g2': 0, 'free': w}, n - 1, 1
                else:
                    if n == 2 and m == 2:
                        continue
                    vals, need, fl = {'g1': n, 'g2': m, 'free': w}, n + m - 1, 2
                tot = sum(vals[r] for r, _ in prof)
                sub = sum(max([fl] + [vals[r] for r, T in prof if t in T]) for t in (1, 2, 3))
                if tot - sub > need:
                    bad.append((name, case, n, m, w))
    print(f"[gain] PL3 gain inequalities, profiles P0-P4: failures {bad}")
    return bad


# ------------------------------------------------------------------ C2+
def c2plus(Mhi=220):
    bad, n = [], 0
    for M in range(12, Mhi + 1):
        lo = M // 2 + 1
        if M <= 40:
            it = itertools.combinations(range(lo, M + 1), 4)
        else:
            it = (Y + (M,) for Y in itertools.combinations(range(lo, M), 3))
        for X in it:
            n += 1
            if not pk(G(X), M, 2, 4):
                bad.append((M, X))
    print(f"[c2plus] C2+ at (2,4): {n} sets (all 4-subsets for M<=40, containing M for "
          f"41<=M<={Mhi}); failures {bad[:10]} (total {len(bad)})")
    return bad


# ------------------------------------------------------------------ R3'
def r3p(Mhi=220):
    bad, n = [], 0
    for M in range(12, Mhi + 1):
        lo2, lo3 = M // 2 + 1, M // 3 + 1
        for X in itertools.combinations(range(lo2, M + 1), 3):
            L, g = math.lcm(*X), G(X)
            for d in range(lo3, lo2):
                if L % d or 2 * d in X:
                    continue
                n += 1
                if not pk(g * d, M, 2, 4):
                    bad.append((M, X, d))
    print(f"[r3p] R3' class at (2,4), 12<=M<={Mhi}: {n} cases, failures {bad[:10]} (total {len(bad)})")
    return bad


# ------------------------------------------------------------------ abstract Tops search
BIG = 6   # atom value class "BIG" means >= 6; all products are capped at 6


def _cprod(v, idx):
    r = 1
    for i in idx:
        r *= v[i]
        if r >= 6:
            return 6
    return r


def atom_search(n, atoms, fixed, thr, ups, leaf_ok, exmins=(), order=None, geq=()):
    """DFS over capped atom values (1..5, BIG) of the variable atoms.
    Returns every full assignment that is Tops-infeasible (thr fails for every assignment
    of atoms to holders), satisfies the upward-closed constraints `ups` (capped product of
    the listed atoms >= bound) and `exmins` (an element whose atoms are all non-BIG has
    exact value >= bound), the symmetry-breaking `geq`, and leaf_ok."""
    NA = len(atoms)
    hold = [sorted(s) for s in atoms]
    order = [i for i in (order or range(NA)) if i not in fixed]
    pos = {i: k for k, i in enumerate(order)}
    res, nodes = [], [0]

    def pareto(states):
        keep = []
        for s in sorted(states, reverse=True):
            if not any(all(k[i] >= s[i] for i in range(n)) for k in keep):
                keep.append(s)
        return keep

    def apply(states, i, val):
        return pareto({tuple(min(6, t[j] * val) if j == x else t[j] for j in range(n))
                       for t in states for x in hold[i]})

    v = [BIG] * NA
    st0 = [tuple([1] * n)]
    for i, val in fixed.items():
        v[i] = val
        if val > 1:
            st0 = apply(st0, i, val)

    def dfs(k, states):
        nodes[0] += 1
        if any(thr(s) for s in states):
            return                       # feasible already with all remaining atoms = 1
        for idx, b in ups:
            if _cprod(v, idx) < b:
                return                   # violated even with all remaining atoms BIG
        for idx, xm in exmins:
            r = 1
            for i in idx:
                if v[i] == BIG:
                    r = None
                    break
                r *= v[i]
            if r is not None and r < xm:
                return
        if k == len(order):
            if leaf_ok(v):
                res.append(tuple(v))
            return
        i = order[k]
        for val in range(BIG, 0, -1):
            if any((a == i and pos.get(b, 99) < k and val < v[b]) or
                   (b == i and pos.get(a, 99) < k and v[a] < val) for a, b in geq):
                continue
            v[i] = val
            dfs(k + 1, states if val == 1 else apply(states, i, val))
        v[i] = BIG

    dfs(0, st0)
    return res, nodes[0]


def _exact(v, ix):
    r = 1
    for i in ix:
        if v[i] == BIG:
            return None
        r *= v[i]
    return r


def _lo(v, ix):
    r = 1
    for i in ix:
        r *= v[i]
    return r


def abstract4(mode, XMIN=111, DMIN=74, build_only=False):
    """mode 'sc'  : self-covering 4-sets in (M/2,M], thresholds (3,4,5,6);
       mode 'half': one element (0) with a singleton atom of value exactly 2, element 0 > 2M/3;
       mode 'r3p' : SC 4-set {a,b,c,delta}, elements 0,1,2 in (M/2,M], element 3 = delta in
                    (M/3,M/2]; delta may take slot j when 2*Top >= 2+j.
    Valid for M >= 2*XMIN - 1 (elements > M/2 >= XMIN - 1/2)."""
    E = list(range(4))
    ATOMS = [frozenset(E)] + [frozenset(set(E) - {l}) for l in E] + \
            [frozenset(p) for p in itertools.combinations(E, 2)]
    names = ['g'] + ['mu%d' % l for l in E] + ['r%d%d' % p for p in itertools.combinations(E, 2)]
    fixed = {}
    if mode == 'half':
        ATOMS.append(frozenset([0]))
        names.append('s0')
        fixed = {len(ATOMS) - 1: 2}
    NA = len(ATOMS)
    ix = {nm: i for i, nm in enumerate(names)}

    def idx(pred):
        return [i for i, s in enumerate(ATOMS) if pred(s)]
    EL = {x: idx(lambda s, x=x: x in s) for x in E}
    full = frozenset(E)
    BR = [0, 1, 2] if mode == 'r3p' else E      # elements in (M/2, M]
    D = 3
    ups = []
    for x in BR:
        ups.append((idx(lambda s, x=x: x in s and s != full), 3 if mode == 'r3p' else 4))
        for y in E:
            if y == x:
                continue
            b2 = 3 if (mode == 'r3p' and y == D) else 2
            ups.append((idx(lambda s, x=x, y=y: x in s and y not in s), b2))
            for z in E:
                if z in (x, y):
                    continue
                ups.append((idx(lambda s, x=x, y=y, z=z: x in s and not (y in s and z in s)), 3))
    if mode == 'r3p':
        for y in BR:
            ups.append((idx(lambda s, y=y: D in s and y not in s), 2))
        ups.append((idx(lambda s: D in s and s != full), 2))
    exmins = [(EL[x], XMIN) for x in BR] + ([(EL[D], DMIN)] if mode == 'r3p' else [])
    PAIRS = [(x, y, idx(lambda s, x=x, y=y: x in s and y not in s),
              idx(lambda s, x=x, y=y: y in s and x not in s)) for x in E for y in E if x < y]

    def leaf(v):
        for x, y, iX, iY in PAIRS:
            a, b = _exact(v, iX), _exact(v, iY)       # x/y = a/b
            alo, blo = _lo(v, iX), _lo(v, iY)
            if mode == 'r3p' and y == D:
                lo_n, lo_d, hi_n, hi_d = 1, 1, 3, 1   # x/delta in (1, 3)
            else:
                lo_n, lo_d, hi_n, hi_d = 1, 2, 2, 1   # ratio in (1/2, 2)
            if a is not None and b is not None:
                if a == b or math.gcd(a, b) != 1:
                    return False
                if not (a * lo_d > b * lo_n and a * hi_d < b * hi_n):
                    return False
            if a is not None and a * lo_d <= blo * lo_n:
                return False
            if b is not None and alo * hi_d >= hi_n * b:
                return False
            if mode != 'r3p' and max(alo, blo) < 3:
                return False
            if mode == 'half' and x == 0:              # other/elem0 = b/a < 3/2
                if a is not None and 2 * blo >= 3 * a:
                    return False
        return True

    if mode == 'r3p':
        def thr(st):
            big = sorted(st[:3])
            for p in range(4):
                slots = [s for s in range(1, 5) if s != p + 1]
                if 2 * st[3] >= 3 + p and all(big[j] >= 2 + slots[j] for j in range(3)):
                    return True
            return False
        order = [ix[nm] for nm in ['r03', 'r13', 'r23', 'r01', 'r02', 'r12', 'mu0', 'mu1', 'mu2', 'mu3', 'g']]
        geq = [(ix['r03'], ix['r13']), (ix['r13'], ix['r23'])]
        perms = [p for p in itertools.permutations(E) if p[3] == 3]
    else:
        def thr(st):
            return all(a >= b for a, b in zip(sorted(st), (3, 4, 5, 6)))
        order = [ix[nm] for nm in ['r01', 'r02', 'r03', 'r12', 'r13', 'r23', 'mu0', 'mu1', 'mu2', 'mu3', 'g']]
        if mode == 'sc':
            geq = [(ix['r01'], ix[o]) for o in ['r02', 'r03', 'r12', 'r13', 'r23']] + \
                  [(ix['r02'], ix[o]) for o in ['r03', 'r12', 'r13']]
            perms = list(itertools.permutations(E))
        else:
            geq = [(ix['r01'], ix['r02']), (ix['r02'], ix['r03'])]
            perms = [p for p in itertools.permutations(E) if p[0] == 0]
    if build_only:
        return dict(ATOMS=ATOMS, names=names, fixed=fixed, thr=thr, ups=ups, leaf=leaf, exmins=exmins)
    t0 = time.time()
    res, nodes = atom_search(4, ATOMS, fixed, thr, ups, leaf, exmins=exmins, order=order, geq=geq)

    def act(perm, v):
        d = {ATOMS[i]: v[i] for i in range(NA)}
        return tuple(d[frozenset(perm[x] for x in s)] for s in ATOMS)
    canon = sorted({min(act(p, v) for p in perms) for v in res})
    pats = [{names[i]: ('BIG' if v[i] == BIG else v[i]) for i in range(NA) if v[i] > 1} for v in canon]
    print(f"[abstract {mode}] XMIN={XMIN}: nodes {nodes}, infeasible patterns {len(res)}, "
          f"orbits {len(canon)} {pats} ({time.time() - t0:.1f}s)")
    return pats


def _matching_size(n, sets):
    match = {}

    def aug(x, seen):
        for j, s in enumerate(sets):
            if x in s and j not in seen:
                seen.add(j)
                if j not in match or aug(match[j], seen):
                    match[j] = x
                    return True
        return False
    return sum(1 for x in range(n) if aug(x, set()))


def abstract4_twophase(mode):
    """Independent cross-check of abstract4: first fix which atoms are BIG (only patterns with
    a big-atom matching number <= 3; a big matching of size 4 gives Tops >= 6 for everyone),
    then search the remaining atoms over values 1..5 (optimistic bound 5 for unassigned)."""
    B = abstract4(mode, build_only=True)
    ATOMS, names, fixed, thr, ups, leaf, exmins = (B[k] for k in
                                                   ("ATOMS", "names", "fixed", "thr", "ups", "leaf", "exmins"))
    E = list(range(4))
    NA = len(ATOMS)
    hold = [sorted(s) for s in ATOMS]
    var = [i for i in range(NA) if i not in fixed]
    if mode == "r3p":
        perms = [p for p in itertools.permutations(E) if p[3] == 3]
    elif mode == "half":
        perms = [p for p in itertools.permutations(E) if p[0] == 0]
    else:
        perms = list(itertools.permutations(E))
    aidx = {s: i for i, s in enumerate(ATOMS)}

    def actset(perm, S):
        return tuple(sorted(aidx[frozenset(perm[x] for x in ATOMS[i])] for i in S))

    def pareto(states):
        keep = []
        for s in sorted(states, reverse=True):
            if not any(all(k[i] >= s[i] for i in range(4)) for k in keep):
                keep.append(s)
        return keep

    def apply(states, i, val):
        return pareto({tuple(min(6, t[j] * val) if j == x else t[j] for j in range(4))
                       for t in states for x in hold[i]})
    t0 = time.time()
    seen, pats = set(), []
    for r in range(len(var) + 1):
        for S in itertools.combinations(var, r):
            c = min(actset(p, S) for p in perms)
            if c in seen:
                continue
            seen.add(c)
            if _matching_size(4, [ATOMS[i] for i in c]) < 4:
                pats.append(c)
    allres, tot = [], 0
    for S in pats:
        v = [None] * NA
        st = [tuple([1] * 4)]
        for i in S:
            v[i] = BIG
            st = apply(st, i, BIG)
        for i, val in fixed.items():
            v[i] = val
            if val > 1:
                st = apply(st, i, val)
        rest = [i for i in range(NA) if v[i] is None]
        nodes = [0]

        def opt(i):
            return v[i] if v[i] is not None else 5

        def dfs(k, states):
            nodes[0] += 1
            if any(thr(x) for x in states):
                return
            for idx, b in ups:
                r = 1
                for i in idx:
                    r *= opt(i)
                if r < b:
                    return
            for idx, xm in exmins:
                if any(v[i] == BIG for i in idx):
                    continue
                r = 1
                for i in idx:
                    r *= opt(i)
                if r < xm:
                    return
            if k == len(rest):
                if leaf(v):
                    allres.append(tuple(v))
                return
            i = rest[k]
            for val in range(5, 0, -1):
                v[i] = val
                dfs(k + 1, states if val == 1 else apply(states, i, val))
            v[i] = None
        dfs(0, st)
        tot += nodes[0]

    def act(perm, v):
        d = {ATOMS[i]: v[i] for i in range(NA)}
        return tuple(d[frozenset(perm[x] for x in s)] for s in ATOMS)
    canon = sorted({min(act(p, v) for p in perms) for v in allres})
    out = [{names[i]: ('BIG' if v[i] == BIG else v[i]) for i in range(NA) if v[i] > 1} for v in canon]
    print(f"[abstract2 {mode}] big patterns {len(pats)}, nodes {tot}, orbits {len(canon)} {out} "
          f"({time.time() - t0:.1f}s)")
    return out


def core4_sets(M):
    """4-sets in (M/2, M] containing M with every delta_x in {x, x/2 (only if x/2 > M/3)}."""
    lo, out = M // 2 + 1, []

    def dl(x, others):
        return math.gcd(x, math.lcm(*others))

    def ok(X):
        for x in X:
            d = dl(x, [y for y in X if y != x])
            if d != x and not (2 * d == x and 3 * d > M):
                return False
        return True

    def rec(ch, start):
        if len(ch) == 4:
            X = tuple(sorted(ch))
            if ok(X):
                out.append(X)
            return
        if len(ch) == 3:
            others = [y for y in ch if y != M]
            r = M // math.gcd(M, math.lcm(*others))
            if r % 2 == 0:
                r //= 2
            for c in range(((max(start, lo) + r - 1) // r) * r, M, r):
                rec(ch + [c], c + 1)
            return
        for c in range(start, M):
            rec(ch + [c], c + 1)
    rec([M], lo)
    return out


def model_sanity(Mlo=221, Mhi=260, Mhi_r3p=224):
    """Every real core set must satisfy the abstract constraints (the model is a relaxation)."""
    from itertools import combinations
    out = {}
    for mode in ("sc", "half", "r3p"):
        B = abstract4(mode, build_only=True)
        ATOMS, ups, leaf, exmins, fixed = B["ATOMS"], B["ups"], B["leaf"], B["exmins"], B["fixed"]
        n = bad = 0
        for M in range(Mlo, (Mhi_r3p if mode == "r3p" else Mhi) + 1):
            cands = []
            if mode == "r3p":
                lo2, lo3 = M // 2 + 1, M // 3 + 1
                for X in combinations(range(lo2, M + 1), 3):
                    L = math.lcm(*X)
                    for d in range(lo3, lo2):
                        if L % d or 2 * d in X or (max(X) != M and 2 * d != M):
                            continue
                        Y = X + (d,)
                        if all(math.gcd(y, math.lcm(*[z for z in Y if z != y])) == y for y in X):
                            cands.append(Y)
            else:
                for X in core4_sets(M):
                    dl = [math.gcd(x, math.lcm(*[y for y in X if y != x])) for x in X]
                    h = [i for i in range(4) if dl[i] != X[i]]
                    if mode == "sc" and not h:
                        cands.append(X)
                    if mode == "half" and len(h) == 1:
                        i0 = h[0]
                        cands.append((X[i0],) + tuple(X[j] for j in range(4) if j != i0))
            for X in cands:
                at = layered_atoms(X)
                v = []
                for s in ATOMS:
                    val = at.get(s, 1)
                    v.append(BIG if val >= 6 else val)
                if mode == "half":
                    assert at.get(frozenset([0]), 1) == 2 and v[-1] == 2
                    assert all(len(s) > 1 for s in at if s != frozenset([0]))
                else:
                    assert all(len(s) > 1 for s in at)
                n += 1
                ok = all(_cprod(v, ix) >= b for ix, b in ups) and leaf(v)
                for ix, xm in exmins:
                    e = _exact(v, ix)
                    if e is not None and e < xm:
                        ok = False
                if not ok:
                    bad += 1
                    print("  model violation", mode, M, X, v)
        out[mode] = (n, bad)
    print(f"[sanity] real core sets {Mlo}<=M<={Mhi} satisfy the abstract constraints: {out}")
    return out


# ------------------------------------------------------------------ SC 5-sets (R5)
def sc_sets(M, k):
    """all self-covering k-sets in (M/2, M] containing M."""
    lo, out = M // 2 + 1, []

    def unc(x, others):
        return x // math.gcd(x, math.lcm(*others)) if others else x

    def rec(ch, start):
        if len(ch) == k:
            X = tuple(sorted(ch))
            if all(unc(x, [y for y in X if y != x]) == 1 for x in X):
                out.append(X)
            return
        if len(ch) == k - 1:
            r = unc(M, [y for y in ch if y != M])
            for c in range(((max(start, lo) + r - 1) // r) * r, M, r):
                rec(ch + [c], c + 1)
            return
        for c in range(start, M):
            rec(ch + [c], c + 1)
    rec([M], lo)
    return out


def layered_atoms(X):
    F = [fac(x) for x in X]
    at = {}
    for p in set().union(*F):
        prev = 0
        for e in sorted({f.get(p, 0) for f in F}):
            if e == 0:
                continue
            s = frozenset(i for i in range(len(X)) if F[i].get(p, 0) >= e)
            at[s] = at.get(s, 1) * p ** (e - prev)
            prev = e
    return at


def tops_ok(X, thr):
    at = list(layered_atoms(X).items())
    T = [1] * len(X)

    def rec(i):
        if i == len(at):
            return all(a >= b for a, b in zip(sorted(T), thr))
        s, val = at[i]
        for x in s:
            T[x] *= val
            if rec(i + 1):
                T[x] //= val
                return True
            T[x] //= val
        return False
    return rec(0)


def is_k4e(X):
    """Hall failure for elements -> nontrivial atoms (Lemma H5 of n5-upper-opus: K4 - e)."""
    at = [s for s, v in layered_atoms(X).items() if v > 1]
    for r in range(1, len(X) + 1):
        for S in itertools.combinations(range(len(X)), r):
            if sum(1 for s in at if s & set(S)) < r:
                return True
    return False


def r5sc(Mhi, Mlo=40):
    t0 = time.time()
    n, plain, topsf = 0, [], []
    for M in range(Mlo, Mhi + 1):
        for X in sc_sets(M, 5):
            n += 1
            if not pk(G(X), M, 1, 5):
                plain.append((M, X, 'K4-e' if is_k4e(X) else 'other'))
            if not tops_ok(X, (2, 3, 4, 5, 6)):
                topsf.append((M, X, 'K4-e' if is_k4e(X) else 'other'))
    oth_p = [f for f in plain if f[2] == 'other']
    oth_t = [f for f in topsf if f[2] == 'other']
    print(f"[r5sc] SC 5-sets, {Mlo}<=M<={Mhi}: {n} sets; plain (1,5) failures {len(plain)} "
          f"(non-K4-e: {oth_p[:5]}); Tops(2..6) failures {len(topsf)} (non-K4-e: {oth_t[:5]}) "
          f"[{time.time() - t0:.1f}s]")
    return plain, topsf


def quick():
    t3p(12, 40)
    m21()
    print("Fam23 example (38,46,57,69): plain (2,4):", pk(G((38, 46, 57, 69)), 69, 2, 4),
          " Tops(3,4,5,6):", tops_ok((38, 46, 57, 69), (3, 4, 5, 6)))


if __name__ == "__main__":
    args = sys.argv[1:] or ["--quick"]
    T0 = time.time()
    if "--quick" in args:
        quick()
    if "--t3p" in args:
        t3p()
    if "--m21" in args:
        m21()
    if "--pl3" in args:
        pl3()
    if "--gain" in args:
        gain()
    if "--c2plus" in args:
        c2plus()
    if "--r3p" in args:
        r3p()
    if "--abstract" in args:
        for m in ("sc", "half", "r3p"):
            abstract4(m)
    if "--abstract2" in args:
        for m in ("sc", "half", "r3p"):
            abstract4_twophase(m)
    if "--sanity" in args:
        model_sanity()
    if "--r5sc" in args:
        r5sc(int(args[args.index("--r5sc") + 1]))
    print(f"total {time.time() - T0:.1f}s")
