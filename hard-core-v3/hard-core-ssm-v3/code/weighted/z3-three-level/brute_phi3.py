#!/usr/bin/env python3
"""Brute-force sanity check for w3check: direct numerical maximisation of
   Omega(R) = sqrt(G(F)) * sum_e t_e sum_e' t_ee' sum_e'' sqrt(t_ee'e'') z_{c(e'')}
over configurations below s (notes/sup-potential-z3.md §7, "Configurations"), written from the
definition only (no duality).  Constraints are built into the parametrisation:
   R_leaf = lam*a,  R_mid = b*lam/prod(1+R_leaf),  R_top = c*lam/prod(1+R_mid),
with a, b, c in [0, 1] (box), so every box point is a configuration and every configuration is
reached.  Multistart projected Adam ascent with batched central-difference gradients (numpy only).
usage: brute_phi3.py DUMP Z P Q EVALOUT [NSTATES] [SEED]
EVALOUT: output of `w3check eval` (columns s deg z bound dual primal mu) for the states to test."""
import sys, struct, numpy as np

dump, zf, P, Q, evf = sys.argv[1:6]
lam = int(P) / int(Q)
d = open(dump, 'rb').read()
nst, ntr = struct.unpack('<QQ', d[:16])
rowp = np.frombuffer(d, '<u8', nst + 1, 16)
col = np.frombuffer(d, '<u4', ntr, 16 + 8 * (nst + 1))
mul = np.frombuffer(d, 'u1', ntr, 16 + 8 * (nst + 1) + 4 * ntr)
z = np.fromfile(zf, '<f8')
rng = np.random.default_rng(int(sys.argv[7]) if len(sys.argv) > 7 else 1)

def children(s):   # transitions expanded with multiplicity
    out = []
    for e in range(rowp[s], rowp[s + 1]): out += [int(col[e])] * int(mul[e])
    return out

def build(s):
    tops = children(s); mids = []; leaves = []; mp_ = []; lp = []
    for i, c in enumerate(tops):
        for c2 in children(c):
            j = len(mids); mids.append(c2); mp_.append(i)
            for c3 in children(c2): leaves.append(z[c3]); lp.append(j)
    nt, nm, nl = len(tops), len(mids), len(leaves)
    Ml = np.zeros((nl, nm)); Ml[np.arange(nl), lp] = 1
    Mm = np.zeros((nm, nt)); Mm[np.arange(nm), mp_] = 1
    return nt, nm, nl, Ml, Mm, np.array(leaves)

def sig(x): return 1 / (1 + np.exp(-x))

def omega(X, nt, nm, nl, Ml, Mm, zl):   # X: (B, nl+nm+nt)
    a, b, c = X[:, :nl], X[:, nl:nl + nm], X[:, nl + nm:]
    Rl = lam * a
    Rm = b * lam * np.exp(-(np.log1p(Rl) @ Ml))
    Rt = c * lam * np.exp(-(np.log1p(Rm) @ Mm))
    tl, tm, tt = Rl / (1 + Rl), Rm / (1 + Rm), Rt / (1 + Rt)
    inner = (np.sqrt(np.maximum(tl, 0)) * zl) @ Ml   # per mid (max: FD steps may leave the box)
    midsum = (tm * inner) @ Mm                     # per top
    S = (tt * midsum).sum(1)
    F = lam * np.exp(-np.log1p(Rt).sum(1))
    return np.sqrt(F / (1 + F)) * S

def maximise(s, starts=12, iters=1500):
    nt, nm, nl, Ml, Mm, zl = build(s)
    n = nl + nm + nt
    f = lambda X: omega(X, nt, nm, nl, Ml, Mm, zl)
    best = 0.0
    inits = [np.full(n, 1.0), np.full(n, 0.5)]
    x = np.zeros(n); x[:nl] = 0.9; x[nl:nl + nm] = 0.7; x[nl + nm:] = 0.3; inits.append(x)
    while len(inits) < starts: inits.append(rng.uniform(0, 1, n))
    h = 1e-7; E = np.eye(n) * h
    for x in inits:
        x = x.copy(); m = np.zeros(n); v = np.zeros(n); lr = 0.02
        for it in range(1, iters + 1):
            Y = np.vstack([x + E, x - E])          # may step 1e-7 outside the box: smooth extension
            fy = f(Y); g = (fy[:n] - fy[n:]) / (2 * h)
            m = 0.9 * m + 0.1 * g; v = 0.999 * v + 0.001 * g * g
            x = np.clip(x + lr * (m / (1 - 0.9 ** it)) / (np.sqrt(v / (1 - 0.999 ** it)) + 1e-14), 0, 1)
            if it % (iters // 6) == 0: lr *= 0.35
        best = max(best, float(f(x[None])[0]))   # x in the box: a genuine configuration
    return best, n

rows = [l.split() for l in open(evf)]
nmax = int(sys.argv[6]) if len(sys.argv) > 6 else len(rows)
viol = 0; worst_gap = 0; out = []
for r in rows[:nmax]:
    s, deg, zs, B, D, prim = int(r[0]), int(r[1]), float(r[2]), float(r[3]), float(r[4]), float(r[5])
    bf, n = maximise(s)
    if zs <= 0: zs = 1.0          # z_s = 0 (stress tests only): print absolute values
    flag = "VIOLATION" if bf > B else ""
    if bf > B: viol += 1
    gap = (B - bf) / B if B > 0 else 0; worst_gap = max(worst_gap, gap)
    print("state %6d deg %d vars %3d  brute/z %.12f  rigorous/z %.12f  float-dual/z %.12f  (bound-brute)/bound %.2e %s"
          % (s, deg, n, bf / zs, B / zs, D / zs, gap, flag), flush=True)
print("states %d  violations (brute > rigorous bound) %d  max (bound-brute)/bound %.3g" % (min(nmax, len(rows)), viol, worst_gap))
