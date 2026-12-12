"""Audit 2026-12-08: independent exact verifier for the window-grammar certificates
(Proposition window).  Own code; reads only the archived JSON certificate.

usage: python3 wincert.py CERT.json.gz RULE [--series NMAX] [--nofilter-test]
RULE in window | N | N1.

What is checked (all in exact integer arithmetic):
  1. the root types {(K, root-allowed sets)} for every K subset of D are certificate types;
  2. closure: every child type produced by the recursion from a certificate type is a
     certificate type (and all reachable types are listed);
  3. U > 0 and x * Phi(U)(tau) <= U(tau) for every certificate type tau, where Phi is
     re-derived here from the paper's text (grammar.py);
  4. 1/x and its decimal.
Optional: --series n computes the number of grammar trees of size <= n via the same
recursion (polynomial arithmetic), for comparison with brute-force counts.
"""
import sys, gzip, json, time, os
from fractions import Fraction
from math import lcm
from collections import defaultdict
sys.path.insert(0, os.path.dirname(__file__))
import grammar as G

path, rule = sys.argv[1], sys.argv[2]
args = sys.argv[3:]
J = json.load(gzip.open(path))
d = J['d']
D = G.dirs(d)
nD = 2 * d
FULL = (1 << nD) - 1

# ---------- read certificate ----------
types = [(int(t[0]), tuple(int(a) for a in t[1])) for t in J['types']]
if 'U' in J:
    Ufr = [Fraction(s) for s in J['U']]
    x = Fraction(J['x'])
    Dd = 1
    for f in Ufr: Dd = lcm(Dd, f.denominator)
    Unum = [int(f * Dd) for f in Ufr]
    roots = [types[i] for i in J['root_type_ids']]
else:
    Dd = int(J['U_den'])
    Unum = [int(u) for u in J['U_num']]
    x = Fraction(int(J['x_num']), int(J['x_den']))
    roots = [types[i] if isinstance(i, int) else (int(i[0]), tuple(i[1])) for i in J['root_types']]
U = dict(zip(types, Unum))
assert len(U) == len(types), "duplicate type keys"
print(f"{os.path.basename(path)}: d={d} rule={rule} types={len(types)} x={x} 1/x={float(1/x):.8f} U_den={Dd}")

# ---------- fast allowed-set machinery (relative vectors as tuples) ----------
def sub(a, b): return tuple(p - q for p, q in zip(a, b))
EXc = {}
def ex_mask(r):
    """mask of h such that |h - r|_1 <= 1 (i.e. g+h in N[g+r])."""
    m = EXc.get(r)
    if m is None:
        m = 0
        for i, h in enumerate(D):
            if G.l1(h, r) <= 1: m |= 1 << i
        EXc[r] = m
    return m

def allowed_fast(g, P):
    m = 0
    for p in P:
        r = sub(p, g)
        if sum(abs(c) for c in r) <= 2:
            m |= ex_mask(r)
    return FULL & ~m

# self-test of allowed_fast against grammar.allowed_mask
import random
random.seed(1)
for _ in range(3000):
    g = tuple(random.randint(-2, 2) for _ in range(d))
    P = [tuple(random.randint(-3, 3) for _ in range(d)) for _ in range(random.randint(0, 8))]
    assert allowed_fast(g, P) == G.allowed_mask(D, g, P)

zero = tuple([0] * d)

TR = {}
def transitions(Kl, pos, Ay, state):
    key = (Kl, pos, Ay, state)
    r = TR.get(key)
    if r is not None: return r
    y = Kl[pos]
    yv = D[y]
    # P cells common to every grandchild of this family: 0, y, children of u, earlier-family cells
    base = [zero, yv] + [D[k] for k in Kl]
    prev = Kl[pos - 1] if pos > 0 else None
    for (a, b) in state:
        if rule == 'window':
            base.append(G.add(D[a], D[b]))
        else:
            if b == y and (rule == 'N' or a == prev):
                base.append(G.add(D[a], D[b]))
    out = []
    s = Ay
    while True:
        tl = G.bits(s)
        P = list(base); masks = []
        for t in tl:
            g = G.add(yv, D[t])
            masks.append(allowed_fast(g, P))
            P.append(g)
        out.append(((s, tuple(masks)), frozenset((y, t) for t in tl)))
        if s == 0: break
        s = (s - 1) & Ay
    TR[key] = out
    return out

def filt(Kl, pos, st, nofilter=False):
    if nofilter: return st
    later = Kl[pos + 1:]
    if rule == 'window':
        keep = []
        for (a, b) in st:
            c = G.add(D[a], D[b])
            if any(G.l1(c, D[z]) <= 3 for z in later): keep.append((a, b))
        return frozenset(keep)
    if rule == 'N':
        return frozenset((a, b) for (a, b) in st if b in later)
    if rule == 'N1':
        y = Kl[pos]
        return frozenset((a, b) for (a, b) in st if a == y and b in later)
    raise ValueError

missing = set()
def phi(tau, val, mul, addf, zero_v, one_v, nofilter=False):
    K, A = tau
    Kl = tuple(G.bits(K))
    assert len(Kl) == len(A)
    states = {frozenset(): one_v}
    for pos in range(len(Kl)):
        new = {}
        for st, w in states.items():
            for ck, added in transitions(Kl, pos, A[pos], st):
                v = val(ck)
                if v is None:
                    missing.add(ck); continue
                ns = filt(Kl, pos, st | added, nofilter)
                prod = mul(w, v)
                new[ns] = addf(new[ns], prod) if ns in new else prod
        states = new
    tot = zero_v
    for w in states.values(): tot = addf(tot, w)
    return tot

# ---------- 1. root types ----------
myroots = []
for Km in range(1 << nD):
    Kl = G.bits(Km)
    myroots.append((Km, G.root_allowed(D, Kl)))
rootset = set(roots)
ok_roots = all(r in U for r in myroots) and set(myroots) == rootset
print(f"root types: mine={len(myroots)} cert={len(rootset)} identical={set(myroots)==rootset} all in cert={all(r in U for r in myroots)}")

# ---------- 2+3. inequality on every certificate type, closure ----------
t0 = time.time()
xn, xd = x.numerator, x.denominator
worst = Fraction(0); worst_tau = None; fails = 0; nonpos = sum(1 for u in Unum if u <= 0)
edges = {}
curK = None
for i, tau in enumerate(sorted(types, key=lambda t: t[0])):
    if tau[0] != curK:
        TR.clear(); curK = tau[0]   # transitions depend on K only through Kl: bound memory
    k = len(tau[1])
    kids = set()
    def val(ck, kids=kids):
        kids.add(ck); return U.get(ck)
    P = phi(tau, val, lambda a, b: a * b, lambda a, b: a + b, 0, 1)
    edges[tau] = kids
    lhs = xn * P
    rhs = xd * U[tau] * Dd ** (k - 1) if k >= 1 else None
    if k == 0:
        lhs = xn * Dd; rhs = xd * U[tau]
    if lhs > rhs: fails += 1
    r = Fraction(lhs, rhs)
    if r > worst: worst, worst_tau = r, tau
    if i % 2000 == 0:
        print(f"  {i}/{len(types)} types, {time.time()-t0:.0f}s, transitions memo {len(TR)}", flush=True)
# closure from roots, over the child-type graph recorded during the check
seen = set(myroots); frontier = list(myroots)
while frontier:
    tau = frontier.pop()
    for ck in edges.get(tau, ()):
        if ck not in seen:
            seen.add(ck); frontier.append(ck)
notincert = [t for t in seen if t not in U]
print(f"inequality x*Phi(U) <= U: failures={fails}, U<=0 entries={nonpos}, max ratio={float(worst):.12f} at {worst_tau}")
print(f"closure: reachable types={len(seen)}, reachable but not in cert={len(notincert)}, missing lookups during check={len(missing)}; cert types not reachable={len(set(types)-seen)}")
print(f"1/x = {x.denominator}/{x.numerator} = {float(1/x):.10f}; time {time.time()-t0:.0f}s")
ALL_OK = ok_roots and fails == 0 and nonpos == 0 and not notincert and not missing
print("VERDICT:", "PASS" if ALL_OK else "FAIL")

# ---------- optional: filter-free cross-check on a sample of types ----------
if '--nofilter-test' in args:
    random.seed(7)
    sample = random.sample(types, min(200, len(types)))
    bad = 0
    for tau in sample:
        a = phi(tau, lambda ck: U.get(ck), lambda a, b: a * b, lambda a, b: a + b, 0, 1)
        TRsave = dict(TR)
        b = phi(tau, lambda ck: U.get(ck), lambda a, b: a * b, lambda a, b: a + b, 0, 1, nofilter=True)
        if a != b: bad += 1
    print(f"filter-free recomputation on {len(sample)} sampled types: mismatches={bad}")

# ---------- optional: series of grammar-tree counts ----------
if '--series' in args:
    n = int(args[args.index('--series') + 1])
    def pmul(a, b):
        c = [0] * (n + 1)
        for i, ai in enumerate(a):
            if ai:
                for j in range(n + 1 - i):
                    c[i + j] += ai * b[j]
        return c
    def padd(a, b): return [p + q for p, q in zip(a, b)]
    Z = [0] * (n + 1); ONE = [1] + [0] * n
    T = {t: Z for t in seen}
    order_list = list(seen)
    for it in range(n):
        NT = {}
        for tau in order_list:
            p = phi(tau, lambda ck: T.get(ck), pmul, padd, Z, ONE)
            NT[tau] = [0] + p[:n]          # multiply by x
        T = NT
    tot = Z
    for r in myroots: tot = padd(tot, T[r])
    print(f"grammar-tree counts n=1..{n}: {tot[1:]}")
