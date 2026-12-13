"""Independent LP certificate for the row inequality (Part III, Lemma F), own formulation.

For b <= M and a nonempty set Q of primes of b:
  variables  z_p in [0,1] (p | b),  c_q >= 0 (q in Q)
  maximize   sum_{q in Q} (v_q(b)/E_min(q)) c_q + sum_{p|b} v_p(b) z_p
  subject to, for q in Q, with k = k_q, and S(i0) = sum_{i=i0}^{k} i, n(i0) = k - i0 + 1:
    (D4)  c_q + (1 + S(i0)) z_q                      <= 1 + n(i0)      for 2 <= i0 <= k+1
    (D5)  c_q + (1 + S(i0)) z_q + sum_p v_p(d) z_p   <= 2 + n(i0)
          for d <= floor(M/q) supported on the primes of b, max(2, v_q(d)+2) <= i0 <= k+1.
If the optimum is <= 2 for every nonempty Q then T(b) <= B(b).

Exact solver: all-integer (fraction-free) primal simplex, Bland's rule, started at the
feasible origin (all right-hand sides are > 0).  Acceptance is NOT based on the simplex:
the dual vector it returns is re-verified from the original data in Fraction arithmetic
(y >= 0, A^T y >= obj, b^T y <= 2), which is a weak-duality proof of optimum <= 2.
"""
from fractions import Fraction as Fr
from itertools import combinations
from math import lcm

from common import factor, k_of, E_min, smooth_upto


class LPError(Exception):
    pass


def solve_lp_int(A, b, c, max_iter=100000):
    """max c.x  s.t.  A x <= b, x >= 0  (integers, b >= 0).
    Returns (opt Fraction, x list of Fractions, y list of Fractions)."""
    m = len(A)
    n = len(c)
    assert all(v >= 0 for v in b)
    T = [list(A[i]) + [b[i]] for i in range(m)]
    obj = list(c) + [0]
    den = 1
    nonb = list(range(n))
    basis = [n + i for i in range(m)]
    it = 0
    while True:
        it += 1
        if it > max_iter:
            raise LPError("iteration limit")
        # Bland: entering variable = smallest index with positive reduced cost
        s = -1
        best = None
        for j in range(n):
            if obj[j] > 0 and (best is None or nonb[j] < best):
                best = nonb[j]
                s = j
        if s < 0:
            break
        # ratio test
        r = -1
        rn = rd = None
        for i in range(m):
            a = T[i][s]
            if a > 0:
                num = T[i][n]
                if r < 0 or num * rd < rn * a or (num * rd == rn * a and basis[i] < basis[r]):
                    r = i
                    rn = num
                    rd = a
        if r < 0:
            raise LPError("unbounded")
        piv = T[r][s]
        rowr = T[r]
        newT = []
        for i in range(m):
            row = T[i]
            if i == r:
                nr = rowr[:]
                nr[s] = den
            else:
                a = row[s]
                if a == 0:
                    if piv == den:
                        nr = row
                    else:
                        nr = [(x * piv) // den for x in row]
                else:
                    nr = [(x * piv - a * y) // den for x, y in zip(row, rowr)]
                    nr[s] = -a
            newT.append(nr)
        os_ = obj[s]
        no = [(x * piv - os_ * y) // den for x, y in zip(obj, rowr)]
        no[s] = -os_
        no[n] = (obj[n] * piv + os_ * rowr[n]) // den
        T = newT
        obj = no
        den = piv
        basis[r], nonb[s] = nonb[s], basis[r]
    opt = Fr(obj[n], den)
    x = [Fr(0)] * n
    for i in range(m):
        if basis[i] < n:
            x[basis[i]] = Fr(T[i][n], den)
    y = [Fr(0)] * m
    for j in range(n):
        if nonb[j] >= n:
            y[nonb[j] - n] = Fr(-obj[j], den)
    return opt, x, y


def verify_dual(A, b, c, y, bound):
    """Exact weak-duality check, independent of the solver:
    y >= 0, (A^T y)_j >= c_j for all j, b.y <= bound.  Returns (ok, b.y)."""
    m = len(A)
    n = len(c)
    if len(y) != m:
        return False, None
    for v in y:
        if v < 0:
            return False, None
    for j in range(n):
        s = Fr(0)
        for i in range(m):
            if y[i] != 0:
                s += A[i][j] * y[i]
        if s < c[j]:
            return False, None
    val = Fr(0)
    for i in range(m):
        if y[i] != 0:
            val += b[i] * y[i]
    return (val <= bound), val


def verify_primal(A, b, x):
    for v in x:
        if v < 0:
            return False
    for i in range(len(A)):
        s = sum(A[i][j] * x[j] for j in range(len(x)))
        if s > b[i]:
            return False
    return True


def build_lp(M, bfac, Q, prune=True):
    """bfac: dict prime->exp of b; Q: tuple of primes (subset of primes of b).
    Returns (A, rhs, obj_int, L, ps, row_info) with objective scaled by L = lcm(E_min(q))."""
    ps = sorted(bfac)
    r = len(ps)
    Q = sorted(Q)
    s = len(Q)
    idx = {p: i for i, p in enumerate(ps)}
    n = r + s
    rows = {}

    def add(row, rhs, info):
        key = (tuple(row), rhs)
        if key not in rows:
            rows[key] = info

    for i in range(r):
        row = [0] * n
        row[i] = 1
        add(row, 1, ("ub", ps[i]))
    for qi, q in enumerate(Q):
        kq = k_of(q, M)
        qidx = idx[q]
        sm = smooth_upto(ps, M // q)
        for i0 in range(2, kq + 2):
            S = sum(range(i0, kq + 1))
            cnt = kq - i0 + 1
            row = [0] * n
            row[r + qi] = 1
            row[qidx] = 1 + S
            add(row, 1 + cnt, ("D4", q, i0))
            cand = [(val, ex) for (val, ex) in sm if ex[qidx] <= i0 - 2]
            if prune:
                cset = set(val for val, ex in cand)
                keep = []
                for val, ex in cand:
                    maximal = True
                    for p in ps:
                        if val * p in cset:
                            maximal = False
                            break
                    if maximal:
                        keep.append((val, ex))
                cand = keep
            for val, ex in cand:
                if val == 1:
                    continue  # (D5) with d = 1 is implied by (D4)
                row = [0] * n
                row[r + qi] = 1
                for t in range(r):
                    row[t] = ex[t]
                row[qidx] += 1 + S
                add(row, 2 + cnt, ("D5", q, i0, val))
    L = 1
    for q in Q:
        L = lcm(L, E_min(q, M))
    obj = [0] * n
    for i, p in enumerate(ps):
        obj[i] = bfac[p] * L
    for qi, q in enumerate(Q):
        obj[r + qi] = bfac[q] * (L // E_min(q, M))
    keys = list(rows.keys())
    A = [list(k[0]) for k in keys]
    rhs = [k[1] for k in keys]
    info = [rows[k] for k in keys]
    return A, rhs, obj, L, ps, info


_cache = {}


def solve_certified(A, rhs, obj, L, use_cache=True):
    """Returns (opt Fraction (unscaled), certified bool, x, y).  certified means: an exact
    dual vector proves optimum <= 2."""
    key = None
    if use_cache:
        key = (tuple(obj), L, frozenset((tuple(a), bb) for a, bb in zip(A, rhs)))
        hit = _cache.get(key)
        if hit is not None:
            return hit[0], hit[1], None, None
    opt, x, y = solve_lp_int(A, rhs, obj)
    ok, val = verify_dual(A, rhs, obj, y, 2 * L)
    # consistency of the solver (not needed for acceptance): strong duality and primal feasibility
    okd, val2 = verify_dual(A, rhs, obj, y, opt)
    if not okd or val2 != opt:
        raise LPError("dual of simplex is not an exact optimality certificate")
    if not verify_primal(A, rhs, x) or sum(o * xx for o, xx in zip(obj, x)) != opt:
        raise LPError("primal of simplex inconsistent")
    res = (opt / L, bool(ok))
    if use_cache:
        _cache[key] = res
    return res[0], res[1], x, y


def subsets_nonempty(ps):
    for t in range(1, len(ps) + 1):
        for Q in combinations(ps, t):
            yield Q


def certify_b(M, b, prune=True, allQ=False, use_cache=True, collect=None):
    """Returns (n_lps, n_fail, max_opt, fails list of (Q, opt))."""
    f = factor(b)
    ps = sorted(f)
    nl = 0
    fails = []
    mx = None
    for Q in subsets_nonempty(ps):
        if not allQ:
            muQ = sum(Fr(f[q], E_min(q, M)) for q in Q)
            if muQ <= 1:
                continue
        A, rhs, obj, L, _, info = build_lp(M, f, Q, prune=prune)
        opt, ok, x, y = solve_certified(A, rhs, obj, L, use_cache=use_cache)
        nl += 1
        if mx is None or opt > mx:
            mx = opt
        if not ok:
            fails.append((Q, opt))
        if collect is not None:
            collect.append((b, Q, opt, x))
    return nl, fails, mx


def certify_M(M, prune=True, allQ=False, use_cache=True, allb=False):
    """Row certificate for one M.  b needs an LP iff mu(b) > 1 (filter F1 only)."""
    nb = 0
    nlp = 0
    fails = []
    mx = None
    mxb = None
    for b in range(2, M + 1):
        f = factor(b)
        m = sum(Fr(e, E_min(p, M)) for p, e in f.items())
        if m <= 1 and not allb:
            continue
        nb += 1
        nl, fl, mo = certify_b(M, b, prune=prune, allQ=allQ, use_cache=use_cache)
        nlp += nl
        for Q, opt in fl:
            fails.append((b, Q, opt))
        if mo is not None and (mx is None or mo > mx):
            mx = mo
            mxb = b
    return {"M": M, "nb": nb, "nlp": nlp, "fails": fails, "maxopt": mx, "maxb": mxb}
