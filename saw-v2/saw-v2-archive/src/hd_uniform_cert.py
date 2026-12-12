"""Uniform-in-d upper bound on mu(Z^d) from the Ponitz-Tittmann automaton (JOURNAL Entry 28).

For d > (max number of axes used by any state), the PT automaton with memory k on Z^d has the
same states for every d and transfer matrix M(q) = q F + G, q = 2d, where
  F = fresh-axis transitions (multiplicity 1 per unit of q),
  G = used-axis transitions, plus multiplicity -2*used on the fresh-axis transition.
(The fresh axis stands for 2(d - used) = q - 2*used directions.)

With t = 1/q we compute, in exact rationals, the 1/q expansion of the Perron eigenvalue
lambda(t) = 1/t + l_0 + l_1 t + ... and eigenvector x(t) = sum x_j t^j (x_0 = 1).
Then for the truncated vector x(t) (orders 0..J+1) and
  Lambda(t) = 1/t + l_0 + ... + l_{J-1} t^{J-1} + C t^J,  C = l_J + delta,
we bound every component of t*(M x - Lambda x), a polynomial in t whose terms of order < J+1
vanish identically and whose t^{J+1} coefficient is exactly -delta, and find an explicit t0 with
  x(t) > 0  and  M x <= Lambda x  for all 0 < t <= t0.
By Collatz-Wielandt (Lemma U) this proves mu(Z^d) <= Lambda(1/(2d)) for all d >= 1/(2 t0).
Smaller d are checked one by one with the usual exact certificate on the automaton built at that d.

Usage (from problems/saw-connective): python3 src/hd_uniform_cert.py --k 8 --J 4 --delta 1
"""
import argparse
import math
import sys
from fractions import Fraction as Fr

import numpy as np

sys.path.insert(0, 'src')
from pt_automaton import build_zd, certify  # noqa: E402


def fresh_target(s, u, k, d, index):
    """Canonical state after a fresh-axis step from s (mirrors build_zd)."""
    def canon(steps):
        relabel, sign, out = {}, {}, []
        for ax, sg in steps:
            if ax not in relabel:
                relabel[ax] = len(relabel)
                sign[ax] = sg
            out.append((relabel[ax], sg * sign[ax]))
        return tuple(out)

    def positions(steps):
        pos = [0] * d
        verts = [tuple(pos)]
        for ax, sg in steps:
            pos[ax] += sg
            verts.append(tuple(pos))
        end = verts[-1]
        return [tuple(a - b for a, b in zip(v, end)) for v in verts]

    if u >= d:
        return None
    new = list(s) + [(u, 1)]
    while new:
        verts = positions(new)
        if len(new) + sum(abs(c) for c in verts[0]) > k:
            new.pop(0)
        else:
            break
    return index[canon(new)]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--k', type=int, default=6)
    ap.add_argument('--J', type=int, default=None, help='order of the free constant C (default k/2)')
    ap.add_argument('--delta', type=Fr, default=Fr(1))
    ap.add_argument('--dmax-check', type=int, default=None)
    args = ap.parse_args()
    k = args.k
    J = args.J if args.J is not None else k // 2
    d_big = 64
    states, src, dst = build_zd(d_big, k)
    n = len(states)
    index = {s: i for i, s in enumerate(states)}
    used = [len({ax for ax, _ in s}) for s in states]
    from collections import Counter
    cnt = Counter(zip(src.tolist(), dst.tolist()))
    Fmap = [fresh_target(s, used[i], k, d_big, index) for i, s in enumerate(states)]
    # G = M(q_big) - q_big F  (exact integers)
    G = Counter()
    for (a, b), m in cnt.items():
        G[(a, b)] += m
    for i in range(n):
        G[(i, Fmap[i])] -= 2 * d_big
    # check: G entries independent of d -> rebuild at another d and compare
    states2, src2, dst2 = build_zd(d_big + 7, k)
    assert states2 == states, 'state set depends on d'
    cnt2 = Counter(zip(src2.tolist(), dst2.tolist()))
    G2 = Counter()
    for (a, b), m in cnt2.items():
        G2[(a, b)] += m
    for i in range(n):
        G2[(i, Fmap[i])] -= 2 * (d_big + 7)
    assert {kk: v for kk, v in G.items() if v} == {kk: v for kk, v in G2.items() if v}, 'M is not qF+G'
    Glist = [(a, b, v) for (a, b), v in G.items() if v]
    max_used = max(used)
    print(f'k={k}: {n} states, max axes used = {max_used}; M(q) = qF + G verified at d={d_big},{d_big+7}')

    # fixed point of the fresh map
    fixed = [i for i in range(n) if Fmap[i] == i]
    assert len(fixed) == 1, fixed
    S = fixed[0]
    # every state reaches S under F
    order_depth = []
    for i in range(n):
        j, steps = i, 0
        while j != S:
            j = Fmap[j]
            steps += 1
            assert steps <= n
    print(f'fresh map has unique fixed point (state {states[S]})')

    def Gmul(x):
        out = [Fr(0)] * n
        for a, b, v in Glist:
            out[a] += v * x[b]
        return out

    def solve(b):
        # (I - F) x = b with x(S) = 0: x(s) = b(s) + x(F(s)); requires b(S) = 0
        assert b[S] == 0
        x = [None] * n
        x[S] = Fr(0)
        for i in range(n):
            path = []
            j = i
            while x[j] is None:
                path.append(j)
                j = Fmap[j]
            for p in reversed(path):
                x[p] = b[p] + x[Fmap[p]]
        return x

    X = [[Fr(1)] * n]
    L = []
    for j in range(1, J + 2):
        rhs = Gmul(X[j - 1])
        for i in range(0, j - 1):
            rhs = [r - L[i] * xv for r, xv in zip(rhs, X[j - 1 - i])]
        lj = rhs[S]  # coefficient multiplying x_0 = 1
        L.append(lj)
        rhs = [r - lj for r in rhs]
        X.append(solve(rhs))
    print('eigenvalue expansion  lambda = q + ' + ' + '.join(f'({l})/q^{i}' for i, l in enumerate(L)))
    lJ = L[J]
    C = lJ + args.delta
    Lam = L[:J] + [C]  # coefficients of t^0..t^J
    print(f'using C = l_{J} + delta = {C} = {float(C):.6f}')

    # residual R(t) = t*(M x - Lambda x) = F x + t G x - (1 + sum Lam_i t^{i+1}) x, x = sum_{j<=J+1} X_j t^j
    deg_x = J + 1
    Fx = [[X[j][Fmap[s]] for s in range(n)] for j in range(deg_x + 1)]
    GX = [Gmul(X[j]) for j in range(deg_x + 1)]
    lam_poly = [Fr(1)] + Lam  # coefficient of t^0 .. t^{J+1}
    maxdeg = deg_x + len(lam_poly)
    R = [[Fr(0)] * n for _ in range(maxdeg + 1)]
    for j in range(deg_x + 1):
        for s in range(n):
            R[j][s] += Fx[j][s]
            R[j + 1][s] += GX[j][s]
            for i, c in enumerate(lam_poly):
                R[i + j][s] -= c * X[j][s]
    for m in range(J + 1):
        assert all(v == 0 for v in R[m]), f'residual order {m} not zero'
    assert all(v == -args.delta for v in R[J + 1]), 'leading residual not -delta'
    # find t0: for t in (0, t0], -delta + sum_{m>J+1} max(R_m(s),0) t^{m-J-1} < 0 for every s,
    # and x(t) >= 1 - sum_j |X_j(s)| t^j > 0.
    def ok(t):
        for s in range(n):
            pos = sum(max(R[m][s], 0) * t ** (m - J - 1) for m in range(J + 2, maxdeg + 1))
            if pos >= args.delta:
                return False
            xs = 1 - sum(abs(X[j][s]) * t ** j for j in range(1, deg_x + 1))
            if xs <= 0:
                return False
        return True
    # bisection over d: smallest d0 with t = 1/(2 d0) ok (ok is monotone in t)
    lo, hi = max_used + 1, 10 ** 6
    assert ok(Fr(1, 2 * hi))
    while lo < hi:
        mid = (lo + hi) // 2
        if ok(Fr(1, 2 * mid)):
            hi = mid
        else:
            lo = mid + 1
    d0 = lo
    print(f'uniform certificate valid for all d >= {d0} (t0 = 1/{2*d0})')

    def Lam_of(d):
        q = Fr(2 * d)
        return q + sum(c / q ** i for i, c in enumerate(Lam))

    # Below d0: first try the same vector x(1/q), exactly, at each d (needs d > max_used so that
    # M(d) = qF + G); where that fails, fall back to the float-guided exact certificate at that d.
    def exact_check(d):
        t = Fr(1, 2 * d)
        x = [sum(X[j][s] * t ** j for j in range(deg_x + 1)) for s in range(n)]
        if min(x) <= 0:
            return False
        q = 2 * d
        Mx = [q * x[Fmap[s]] for s in range(n)]
        for a, b, v in Glist:
            Mx[a] += v * x[b]
        lam = Lam_of(d)
        return all(Mx[s] <= lam * x[s] for s in range(n))
    d_exact = d0
    while d_exact - 1 > max_used and exact_check(d_exact - 1):
        d_exact -= 1
    print(f'same vector, exact rational check: Mx <= Lambda x holds for every d in [{d_exact}, {d0}]')
    dmax = args.dmax_check or d_exact - 1
    worst = None
    for d in range(2, dmax + 1):
        st, s2, t2 = build_zd(d, k)
        est, best, _ = certify(s2, t2, len(st))
        bound = Lam_of(d)
        fine = best <= bound
        print(f'  d={d:3d}: states {len(st):6d}  certified rho <= {float(best):.10f}  Lambda(d) = {float(bound):.10f}  {"OK" if fine else "FAILS"}')
        if not fine:
            worst = d
    print('largest d where the formula fails:', worst)


if __name__ == '__main__':
    main()
