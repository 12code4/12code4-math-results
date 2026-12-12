"""Lower bounds on mu(Z^d) for every d, from Theorem H (notes/z3-lower-opus.md,
Theorem 2) with the window-2 automaton in the p -> infinity (potential) form.

Theorem H, p -> infinity (proof: Theorem 2 steps 1-3, then S_n <= c_n max_eta W(eta)):
if phi > 0 on the automaton states and w(q,b) <= gamma phi(delta(q,b))/phi(q) for
every transition, then mu >= (2d-1)/gamma.

Window-2 automaton (d >= 3): states S (last two steps equal) and T (last two
steps perpendicular), taboo set R = {-y, -x-y}.  Transitions S->S, S->T, T->S and
three kinds of T->T (e = x, e = -x, e = a new axis).  With phi(S) = 1,
phi(T) = sqrt(W_ST/W_TS) one may take
    gamma = max(W_SS, W_TT1, W_TT2, W_TT3, sqrt(W_ST W_TS)).
(The start states are visited once and only change the constant.)

Loop weight upper bound: w(q,e) = sum_n N_n(q,e) z^n with z = z_c = 1/(2d-1);
    w <= 1 + sum_{4<=n<=N} N_n(q,e) z^n + R_N,
    R_N := sum_{n>N} L_n z^n = C2(0,0) - sum_{n<=N} L_n z^n,
where L_n counts all NBW closed walks (N_n <= L_n), and
    C2(0,0; z_c) = (2d-2)/(2d-1) * C(0)        (HSS (2.13), Ihara)
with C(0) = sum_m p_2m(0) the critical SRW Green function at 0.

C(0) upper bound: exact p_2m(0) for m <= M, then
    p_2m(0) <= m!/d^m                      (all m; W_2m <= binom(2m,m) m! d^m)
    p_2m(0) <= 2 (pi d/(16 m))^(d/2)       (all m; |phi|^2m <= e^{-2m(1-phi)} + e^{-2m(1+phi)},
                                             e^{-u} I_0(u) <= sqrt(pi/(8u)))
Usage:
    python3 src/hd_lower_uniform.py --dmin 7 --dmax 200 --N 12      (per-d table)
    python3 src/hd_lower_uniform.py --uniform --D1 200 --C 19        (uniform part)
"""
import argparse
import math
import sys
import time
from fractions import Fraction as Fr

import mpmath
from mpmath import iv

sys.path.insert(0, __file__.rsplit('/', 1)[0])
from hd_lower_loops import loop_poly, CLASSES, peval  # noqa: E402

iv.dps = 60
PI_UP = Fr(355, 113)          # > pi


# ---------------------------------------------------------------- loops
def loop_tables(N):
    L = {n: loop_poly(n, 0, [], None) for n in range(4, N + 1, 2)}
    W = {c: {n: loop_poly(n, *CLASSES[c]) for n in range(4, N + 1, 2)} for c in CLASSES}
    return L, W


# ---------------------------------------------------------------- SRW
def partitions(n, maxpart=None):
    if maxpart is None:
        maxpart = n
    if n == 0:
        yield []
        return
    for k in range(min(n, maxpart), 0, -1):
        for rest in partitions(n - k, k):
            yield [k] + rest


def p2m_poly(m):
    """p_2m(0) * (2d)^(2m) / (2m)! = sum over partitions lam of m of
    (d)_{l(lam)} / (prod mult! prod lam_i!^2): returned as list of
    (Fraction coefficient, number of parts)."""
    out = {}
    for lam in partitions(m):
        den = 1
        mult = {}
        for k in lam:
            mult[k] = mult.get(k, 0) + 1
            den *= math.factorial(k) ** 2
        for v in mult.values():
            den *= math.factorial(v)
        l = len(lam)
        out[l] = out.get(l, Fr(0)) + Fr(1, den)
    return out


def p2m_exact(m, d, cache={}):
    if m not in cache:
        cache[m] = p2m_poly(m)
    s = Fr(0)
    for l, c in cache[m].items():
        ff = 1
        for i in range(l):
            ff *= (d - i)
        s += c * ff
    return s * math.factorial(2 * m) / Fr(2 * d) ** (2 * m)


def walks_dp(d, Mp):
    """Exact W_2m(d) for m <= Mp by convolution over coordinates (small d)."""
    binom = math.comb
    base = [binom(2 * m, m) for m in range(Mp + 1)]
    cur = base[:]
    for _ in range(d - 1):
        new = [0] * (Mp + 1)
        for m in range(Mp + 1):
            s = 0
            for k in range(m + 1):
                s += binom(2 * m, 2 * k) * base[k] * cur[m - k]
            new[m] = s
        cur = new
    return cur


def bessel_tail_up(d, m0):
    """Upper bound (Fraction) for sum_{m >= m0} 2 (pi d/(16 m))^(d/2), m0 > pi d/16."""
    # sum_{m>=m0} f(m) <= f(m0) + int_{m0}^inf f,  f decreasing
    x = iv.mpf(PI_UP.numerator) / PI_UP.denominator * d / (16 * iv.mpf(m0))
    f0 = 2 * x ** (iv.mpf(d) / 2)
    integ = f0 * m0 / (iv.mpf(d) / 2 - 1)
    up = (f0 + integ).b
    return mpf_to_fr(up)


def mpf_to_fr(x):
    man, exp = mpmath.mpf(x).man_exp
    return Fr(man) * Fr(2) ** exp


def C0_upper(d, M_part=16, small_d=30):
    """Rigorous upper bound on C(0) (Fraction) and a note on how it was obtained."""
    if d < small_d:
        # exact walk counts up to Mp, Bessel bound beyond
        Mp = 60
        while True:
            tail = bessel_tail_up(d, Mp + 1)
            if tail < Fr(1, 10 ** 2) / (2 * d) ** 4 or Mp >= 1500:
                break
            Mp = int(Mp * 1.5)
        W = walks_dp(d, Mp)
        s = sum(Fr(W[m], (2 * d) ** (2 * m)) for m in range(Mp + 1))
        return s + tail, f'exact m<={Mp}, Bessel tail {float(tail):.2e}'
    M = M_part
    s = sum(p2m_exact(m, d) for m in range(M + 1))
    # m!/d^m for M < m <= d
    mid = Fr(0)
    term = Fr(math.factorial(M + 1), d ** (M + 1))
    for m in range(M + 1, d + 1):
        mid += term
        term = term * (m + 1) / d
    tail = bessel_tail_up(d, d + 1)
    return s + mid + tail, f'exact m<={M}, m!/d^m to d ({float(mid):.2e}), Bessel {float(tail):.2e}'


# ---------------------------------------------------------------- per-d bound
def iv_fr(x):
    """Exact Fractions (lo, hi) of an mpmath interval."""
    from mpmath import libmp
    a = libmp.to_rational(x._mpi_[0])
    b = libmp.to_rational(x._mpi_[1])
    return Fr(*a), Fr(*b)


def per_d(d, L, Wt, N):
    z = Fr(1, 2 * d - 1)
    q = 2 * d - 1
    C0, how = C0_upper(d)
    SL = 1 + sum(peval(L[n], d) * z ** n for n in L)
    R = Fr(q - 1, q) * C0 - SL
    assert R > 0
    w = {c: 1 + sum(peval(Wt[c][n], d) * z ** n for n in Wt[c]) + R for c in Wt}
    single = max(w['SS'], w['TT1'], w['TT2'], w['TT3'])
    pair = w['ST'] * w['TS']
    if pair <= single * single:
        lo = Fr(2 * d - 1) / single          # exact
        which = max(['SS', 'TT1', 'TT2', 'TT3'], key=lambda c: w[c])
    else:
        gam = iv.sqrt(iv.mpf(pair.numerator) / pair.denominator)
        lo = iv_fr(iv.mpf(2 * d - 1) / gam)[0]
        which = 'ST*TS'
    t = Fr(1, 2 * d)
    main = 2 * d - 1 - t - 3 * t * t
    Cd = (main - lo) * (2 * d) ** 3
    return lo, Cd, which, R, how


# ---------------------------------------------------------------- uniform part
# Exact polynomials in t: lists of Fractions, lowest degree first.
def qadd(p, q):
    n = max(len(p), len(q))
    return [(p[i] if i < len(p) else 0) + (q[i] if i < len(q) else 0) for i in range(n)]


def qmul(p, q):
    out = [Fr(0)] * (len(p) + len(q) - 1)
    for i, a in enumerate(p):
        if a:
            for j, b in enumerate(q):
                out[i + j] += a * b
    return out


def qpow(p, k):
    out = [Fr(1)]
    for _ in range(k):
        out = qmul(out, p)
    return out


def qscale(p, c):
    return [c * a for a in p]


def mono(k, c=1):
    return [Fr(0)] * k + [Fr(c)]


def uniform(L, Wt, N, D1, C, M=16, K=9):
    """Prove (1/t-1)/gamma >= 1/t-1-t-3t^2-C t^3 for every d >= D1 (t = 1/(2d)).

    Everything is multiplied by (1-t)^N:  E(t) = E_num(t)/(1-t)^N, and
        G(t) := t (1-t)^N [(1/t - 1) - target(t) E(t)]
              = (1-t)^(N+1) - (1 - t - t^2 - 3t^3 - C t^4) E_num(t)
    must be >= 0 on (0, t1], t1 = 1/(2 D1).  Sufficient test used: with g_k0 the
    first nonzero coefficient, g_k0 > 0 and g_k0 > sum_{k>k0} |g_k| t1^(k-k0).

    C(0) <= P_M + 2 (M+1)!/d^(M+1) + X(d) for d >= D1, where
      * m in (M, d/2]: m!/d^m with ratios (m+1)/d <= 1/2, sum <= 2 (M+1)!/d^(M+1);
      * m in (d/2, d]: at most d/2 terms, each <= (1/2 + 1/d)^(d/2) <= e 2^(-d/2);
      * m > d: 2 (pi d/(16 m))^(d/2), sum <= 2 (pi/16)^(d/2) (1 + 2d/(d-2)) <= 8 2^(-d/2);
      so X(d) <= (e d/2 + 8) 2^(-d/2) <= 2d 2^(-d/2) <= (2d)^(-K) = t^K, the last step
      because (K+1) log2(2d) <= d/2 holds at D1 and d/2 - (K+1) log2(2d) increases
      for d >= 2(K+1)/ln 2.
    """
    assert D1 >= 12 and D1 >= 2 * (K + 1) / math.log(2) and M + 1 <= D1 // 2
    assert (K + 1) * math.log2(2 * D1) <= D1 / 2
    C = Fr(C)
    t1 = Fr(1, 2 * D1)
    omt = [Fr(1), Fr(-1)]                       # 1 - t

    def loopsum(table):
        """(1-t)^N * sum_n poly_n(d) z^n, d = 1/(2t), z = t/(1-t)."""
        out = [Fr(0)]
        for n, p in table.items():
            part = [Fr(0)]
            for i, c in enumerate(p):           # c d^i z^n = c 2^-i t^(n-i) / (1-t)^n
                part = qadd(part, mono(n - i, Fr(c, 2 ** i)))
            out = qadd(out, qmul(part, qpow(omt, N - n)))
        return out

    one_N = qpow(omt, N)
    SLnum = qadd(one_N, loopsum(L))
    # P_M(t) = sum_m p_2m(0), p_2m = (2m)! t^(2m) sum_lam c_lam (2t)^(-l) prod_{i<l}(1 - 2 i t)
    PM = [Fr(0)]
    for m in range(M + 1):
        for l, c in p2m_poly(m).items():
            ff = [Fr(1)]
            for i in range(l):
                ff = qmul(ff, [Fr(1), Fr(-2 * i)])
            PM = qadd(PM, qmul(ff, mono(2 * m - l, c * math.factorial(2 * m) / Fr(2) ** l)))
    C0b = qadd(qadd(PM, mono(M + 1, 2 * math.factorial(M + 1) * 2 ** (M + 1))), mono(K))
    # R_up * (1-t)^N = (1-2t)(1-t)^(N-1) C0b - SLnum
    Rnum = qadd(qmul(qmul([Fr(1), Fr(-2)], qpow(omt, N - 1)), C0b), qscale(SLnum, -1))
    Wnum = {c: qadd(one_N, loopsum(Wt[c])) for c in Wt}
    cands = {c: qadd(Wnum[c], Rnum) for c in ('SS', 'TT1', 'TT2', 'TT3')}
    cands['(ST+TS)/2'] = qadd(qscale(qadd(Wnum['ST'], Wnum['TS']), Fr(1, 2)), Rnum)
    tgt = [Fr(1), Fr(-1), Fr(-1), Fr(-3), -C]
    ok = True
    # sanity: R_up must vanish to order t^(N/2+1) (cancellation of the identity)
    kR = next(i for i, c in enumerate(Rnum) if c != 0)
    print(f'  R_up(t)(1-t)^N starts at t^{kR} with coefficient {float(Rnum[kR]):.6g}')
    for name, E in cands.items():
        G = qadd(qpow(omt, N + 1), qscale(qmul(tgt, E), -1))
        k0 = next(i for i, c in enumerate(G) if c != 0)
        g0 = G[k0]
        rest = sum(abs(G[k]) * t1 ** (k - k0) for k in range(k0 + 1, len(G)))
        good = g0 > 0 and g0 > rest
        print(f'  {name}: G = {float(g0):.6g} t^{k0} + ...; |rest| at t1 <= {float(rest):.6g} '
              f'-> {"OK" if good else "FAIL"}', flush=True)
        ok = ok and good
    return ok


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--dmin', type=int, default=7)
    ap.add_argument('--dmax', type=int, default=40)
    ap.add_argument('--N', type=int, default=12)
    ap.add_argument('--dlist', type=str, default='')
    ap.add_argument('--uniform', action='store_true')
    ap.add_argument('--D1', type=int, default=200)
    ap.add_argument('--C', type=str, default='19')
    args = ap.parse_args()
    t0 = time.time()
    L, Wt = loop_tables(args.N)
    print(f'# loops to length {args.N}: {time.time()-t0:.1f}s', flush=True)
    if args.uniform:
        ok = uniform(L, Wt, args.N, args.D1, args.C)
        print(f'# uniform: mu(Z^d) >= 2d-1-1/(2d)-3/(2d)^2-{args.C}/(2d)^3 for all d >= {args.D1}: '
              f'{"PROVED (exact rational coefficient test)" if ok else "NOT shown"}  ({time.time()-t0:.1f}s)')
        return
    ds = [int(x) for x in args.dlist.split(',')] if args.dlist else range(args.dmin, args.dmax + 1)
    worst = None
    for d in ds:
        lo, Cd, which, R, how = per_d(d, L, Wt, args.N)
        if worst is None or Cd > worst[0]:
            worst = (Cd, d)
        print(f'd={d}: mu >= {math.floor(lo * 10**12) / 10**12:.12f}  C(d) <= {math.ceil(Cd * 10**6) / 10**6:.6f}  '
              f'[max {which}; tail R_N={float(R):.3e}; C(0): {how}]', flush=True)
    print(f'# max C(d) over these d: {float(worst[0]):.6f} at d={worst[1]}  ({time.time()-t0:.1f}s)')


if __name__ == '__main__':
    main()
