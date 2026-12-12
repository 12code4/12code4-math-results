"""Uniform-in-d upper bound on mu(Z^d), integer/numpy version of hd_uniform_cert.py (JOURNAL Entry 30).

Same method as hd_uniform_cert.py (Entry 28), rewritten so that k = 12 (about 2*10^5 states) runs:
  * the automaton is built once with symbolic fresh multiplicity q - 2*used (q = 2d), giving
    M(q) = q F + G directly; it is checked against build_zd at one explicit d > u_max;
  * the 1/q expansion is computed in exact integers (int64 with an overflow guard);
  * the uniform sign check and the below-threshold checks use exact Python integers
    (numpy object arrays), with float bisection only to locate the threshold.
Smaller d (2 <= d <= u_max, where M is not qF + G) get the usual per-d exact certificate.

Usage (from problems/saw-connective): python3 src/hd_uniform_fast.py --k 12 --delta 3000
"""
import argparse
import sys
import time
from fractions import Fraction as Fr

import numpy as np

sys.path.insert(0, 'src')
from pt_automaton import build_zd, certify  # noqa: E402

BIG = 2 ** 62


def canon(steps):
    relabel, sign, out = {}, {}, []
    for ax, sg in steps:
        if ax not in relabel:
            relabel[ax] = len(relabel)
            sign[ax] = sg
        out.append((relabel[ax], sg * sign[ax]))
    return tuple(out)


def trim(new, d, k):
    while new:
        pos = [0] * d
        for ax, sg in new:
            pos[ax] += sg
        # oldest vertex relative to the endpoint is -pos
        if len(new) + sum(abs(c) for c in pos) > k:
            new.pop(0)
        else:
            break
    return new


def build_symbolic(k):
    """States of the PT automaton for any d > u_max, with F (fresh child) and G (integer edges)."""
    d = k + 1  # more axes than any state can use
    index = {(): 0}
    states = [()]
    F = []
    gs, gd, gv = [], [], []
    i = 0
    while i < len(states):
        s = states[i]
        pos = [0] * d
        verts = [tuple(pos)]
        for ax, sg in s:
            pos[ax] += sg
            verts.append(tuple(pos))
        end = verts[-1]
        occ = {tuple(a - b for a, b in zip(v, end)) for v in verts}
        used = len({ax for ax, _ in s})
        assert used < d
        moves = [(ax, sg, False) for ax in range(used) for sg in (1, -1)] + [(used, 1, True)]
        fresh_child = None
        for ax, sg, fresh in moves:
            e = [0] * d
            e[ax] = sg
            if tuple(e) in occ:
                assert not fresh
                continue
            new = trim(list(s) + [(ax, sg)], d, k)
            c = canon(new)
            j = index.get(c)
            if j is None:
                j = len(states)
                index[c] = j
                states.append(c)
            if fresh:
                fresh_child = j
                if used:
                    gs.append(i); gd.append(j); gv.append(-2 * used)
            else:
                gs.append(i); gd.append(j); gv.append(1)
        F.append(fresh_child)
        i += 1
    return (states, np.array(F, dtype=np.int64), np.array(gs, dtype=np.int64),
            np.array(gd, dtype=np.int64), np.array(gv, dtype=np.int64))


def gmul(gs, gd, gv, x, n):
    out = np.zeros(n, dtype=x.dtype)
    np.add.at(out, gs, gv * x[gd])
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--k', type=int, default=12)
    ap.add_argument('--J', type=int, default=None)
    ap.add_argument('--delta', type=int, default=1000)
    ap.add_argument('--check-d', type=int, default=None, help='explicit d for the build_zd cross-check')
    args = ap.parse_args()
    k, delta = args.k, args.delta
    J = args.J if args.J is not None else k // 2
    t_start = time.time()
    states, F, gs, gd, gv = build_symbolic(k)
    n = len(states)
    used = np.array([len({ax for ax, _ in s}) for s in states])
    u_max = int(used.max())
    print(f'k={k}: {n} states, u_max = {u_max}, {len(gs)} G entries  ({time.time()-t_start:.0f}s)', flush=True)

    # cross-check M(q) = qF + G against the production generator at one explicit d > u_max
    dc = args.check_d or (u_max + 1)
    st2, s2, t2 = build_zd(dc, k)
    assert st2 == states, 'state lists differ'
    q = 2 * dc
    key = lambda a, b: a.astype(np.int64) * n + b
    rk, rc = np.unique(key(s2, t2), return_counts=True)
    mine_keys = np.concatenate([key(np.arange(n), F), key(gs, gd)])
    mine_vals = np.concatenate([np.full(n, q, dtype=np.int64), gv])
    mk, inv = np.unique(mine_keys, return_inverse=True)
    mv = np.zeros(len(mk), dtype=np.int64)
    np.add.at(mv, inv, mine_vals)
    keep = mv != 0
    a, b = (rk, rc), (mk[keep], mv[keep])
    assert np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1]), 'M(q) != qF + G at the check dimension'
    del st2, s2, t2
    print(f'M(q) = qF + G matches build_zd at d = {dc}  ({time.time()-t_start:.0f}s)', flush=True)

    fixed = np.nonzero(F == np.arange(n))[0]
    assert len(fixed) == 1, fixed
    S = int(fixed[0])
    # topological order toward S (every state reaches S under F)
    depth = np.full(n, -1, dtype=np.int64)
    depth[S] = 0
    for i in range(n):
        path, j = [], i
        while depth[j] < 0:
            path.append(j)
            j = F[j]
            assert len(path) <= n
        for p in reversed(path):
            depth[p] = depth[F[p]] + 1
    order = np.argsort(depth, kind='stable')  # S first, then increasing depth
    print(f'fresh map: unique fixed point {states[S]}, max depth {depth.max()}', flush=True)

    def solve(b):
        assert b[S] == 0
        x = np.zeros(n, dtype=np.int64)
        for dep in range(1, int(depth.max()) + 1):
            idx = order[np.searchsorted(depth[order], dep, 'left'):np.searchsorted(depth[order], dep, 'right')]
            x[idx] = b[idx] + x[F[idx]]
        return x

    X = [np.ones(n, dtype=np.int64)]
    L = []
    for j in range(1, J + 2):
        rhs = gmul(gs, gd, gv, X[j - 1], n)
        for i in range(0, j - 1):
            rhs = rhs - L[i] * X[j - 1 - i]
        lj = int(rhs[S])
        L.append(lj)
        rhs = rhs - lj
        xj = solve(rhs)
        assert np.abs(xj).max() < BIG // (1 << 20), 'int64 headroom'
        X.append(xj)
    print('eigenvalue expansion  lambda = q + ' + ' + '.join(f'({l})/q^{i}' for i, l in enumerate(L)), flush=True)
    C = L[J] + delta
    Lam = L[:J] + [C]
    print(f'using C = l_{J} + delta = {C}', flush=True)

    # residual R(t) = F x + t G x - (1 + sum Lam_i t^{i+1}) x, x = sum_{j <= J+1} X_j t^j  (exact, object ints)
    deg_x = J + 1
    lam_poly = [1] + Lam
    maxdeg = deg_x + len(lam_poly)
    Xo = [xj.astype(object) for xj in X]
    R = [np.zeros(n, dtype=object) for _ in range(maxdeg + 1)]
    for j in range(deg_x + 1):
        R[j] = R[j] + Xo[j][F]
        R[j + 1] = R[j + 1] + gmul(gs, gd, gv.astype(object), Xo[j], n)
        for i, c in enumerate(lam_poly):
            R[i + j] = R[i + j] - c * Xo[j]
    for m in range(J + 1):
        assert all(v == 0 for v in R[m]), f'residual order {m} not zero'
    assert all(v == -delta for v in R[J + 1]), 'leading residual not -delta'
    Pos = [np.where(R[m] > 0, R[m], 0) for m in range(J + 2, maxdeg + 1)]
    Abs = [np.abs(Xo[j]) for j in range(1, deg_x + 1)]

    def ok_exact(d):
        # t = 1/q: sum_m Pos_m q^{-(m-J-1)} < delta  <=>  sum_m Pos_m q^{maxdeg-m} < delta q^{maxdeg-J-1}
        q = 2 * d
        lhs = sum(p * q ** (maxdeg - m) for m, p in zip(range(J + 2, maxdeg + 1), Pos))
        if not all(v < delta * q ** (maxdeg - J - 1) for v in lhs):
            return False
        xs = sum(aj * q ** (deg_x - j) for j, aj in zip(range(1, deg_x + 1), Abs))
        return all(v < q ** deg_x for v in xs)

    Posf = [p.astype(float) for p in Pos]
    Absf = [a_.astype(float) for a_ in Abs]

    def ok_float(d):
        t = 1.0 / (2 * d)
        lhs = sum(p * t ** (m - J - 1) for m, p in zip(range(J + 2, maxdeg + 1), Posf))
        xs = sum(a_ * t ** j for j, a_ in zip(range(1, deg_x + 1), Absf))
        return lhs.max() < delta * (1 - 1e-9) and xs.max() < 1 - 1e-9

    lo, hi = u_max + 1, 10 ** 6
    assert ok_float(hi)
    while lo < hi:
        mid = (lo + hi) // 2
        if ok_float(mid):
            hi = mid
        else:
            lo = mid + 1
    d0 = lo
    while not ok_exact(d0):
        d0 += 1
    print(f'uniform certificate valid for all d >= {d0} (exact; monotone in t)  ({time.time()-t_start:.0f}s)', flush=True)

    def Lam_of(d):
        q = Fr(2 * d)
        return q + sum(Fr(c) / q ** i for i, c in enumerate(Lam))

    gvo = gv.astype(object)

    def exact_check(d):
        q = 2 * d
        xi = sum(Xo[j] * q ** (deg_x - j) for j in range(deg_x + 1))  # q^deg_x * x(1/q)
        if not all(v > 0 for v in xi):
            return False
        Mx = q * xi[F] + gmul(gs, gd, gvo, xi, n)
        # Lambda(q) * q^J = q^{J+1} + sum_i Lam_i q^{J-i}
        lamq = q ** (J + 1) + sum(c * q ** (J - i) for i, c in enumerate(Lam))
        return all(v <= 0 for v in Mx * q ** J - lamq * xi)

    failed_same_vector = []
    for d in range(d0 - 1, u_max, -1):
        if not exact_check(d):
            failed_same_vector.append(d)
    print(f'same vector, exact: holds for d in [{u_max+1}, {d0}] except {failed_same_vector}  ({time.time()-t_start:.0f}s)', flush=True)
    def certify_qfg(d, iters=6000, tol=1e-15):
        # same certificate as pt_automaton.certify, on M = qF + G (valid for d > u_max)
        q = 2 * d
        x = np.ones(n)
        gvf = gv.astype(float)
        lam_old = 0.0
        for it in range(iters):
            y = q * x[F] + gmul(gs, gd, gvf, x, n) + x
            lam = y.max()
            x = y / lam
            if abs(lam - lam_old) < tol * lam and it > 50:
                break
            lam_old = lam
        xi = np.floor(x * 2 ** 40).astype(np.int64) + 1
        mx = q * xi[F] + gmul(gs, gd, gv, xi, n)
        r = mx / xi
        cand = np.nonzero(r >= r.max() * (1 - 1e-12))[0]
        return max(Fr(int(mx[c]), int(xi[c])) for c in cand)

    worst = None
    for d in sorted(set(range(2, u_max + 1)) | set(failed_same_vector)):
        if d > u_max:
            best, nst = certify_qfg(d), n
        else:
            st, s2, t2 = build_zd(d, k)
            est, best, _ = certify(s2, t2, len(st))
            nst = len(st)
        bound = Lam_of(d)
        fine = best <= bound
        print(f'  d={d:3d}: states {nst:7d}  certified rho <= {float(best):.10f}  Lambda(d) = {float(bound):.10f}  {"OK" if fine else "FAILS"}', flush=True)
        if not fine:
            worst = d
    print('largest d where the formula fails:', worst)
    print(f'total {time.time()-t_start:.0f}s')


if __name__ == '__main__':
    main()
