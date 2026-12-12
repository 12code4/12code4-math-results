#!/usr/bin/env python3
"""Referee code (Fable checker, 2026-12-07), written before reading src/hd_lower_*.py.

Uniform step of Theorem L:  mu(Z^d) >= 2d - 1 - t - 3t^2 - C t^3  (t = 1/(2d))
for EVERY d >= D1, from the window-2 Theorem H automaton in its p -> infinity form.

Everything is exact rational arithmetic (sympy QQ polynomials in t).

usage: uniform.py loop_polys.json [N] [M]
"""
import sys, json, math
from fractions import Fraction as Fr
import sympy as sp

t = sp.symbols('t')
d_ = sp.symbols('d')
polys = json.load(open(sys.argv[1]))
N = int(sys.argv[2]) if len(sys.argv) > 2 else 16      # exact loop counts to length N
M = int(sys.argv[3]) if len(sys.argv) > 3 else 16      # exact p_{2m}(0), m <= M


def P(key):
    c = polys.get(key, [0])
    return sp.Poly(sum(sp.Integer(a) * d_**i for i, a in enumerate(c)), d_, domain='QQ')


# ---------- 1. simple-random-walk return counts W_{2m}(d) = (2d)^{2m} p_{2m}(0) ----------
def W_polys(M):
    """W_{2m}(d) = (2m)! [x^m] (sum_k x^k/k!^2)^d = (2m)! sum_j C(d,j) [x^m] f^j."""
    f = [Fr(0)] + [Fr(1, math.factorial(k) ** 2) for k in range(1, M + 1)]
    powers = [[Fr(1)] + [Fr(0)] * M]
    for j in range(1, M + 1):
        prev = powers[-1]
        cur = [Fr(0)] * (M + 1)
        for a in range(M + 1):
            if prev[a]:
                for b in range(1, M + 1 - a):
                    cur[a + b] += prev[a] * f[b]
        powers.append(cur)
    res = []
    for m in range(M + 1):
        expr = sp.Integer(0)
        for j in range(0, m + 1):
            c = powers[j][m]
            if c:
                binom = sp.Integer(1)
                for i in range(j):
                    binom = binom * (d_ - i)
                expr += sp.Rational(c.numerator, c.denominator) * binom / sp.factorial(j)
        res.append(sp.Poly(sp.expand(expr * sp.factorial(2 * m)), d_, domain='QQ'))
    return res


W = W_polys(max(M, N // 2))
for m in range(0, 7):   # sanity: d = 1 -> C(2m,m), d = 2 -> C(2m,m)^2
    assert W[m].eval(1) == math.comb(2 * m, m) and W[m].eval(2) == math.comb(2 * m, m) ** 2

# ---------- 2. identity check: sum_n L_n z^n = (1-z^2) sum_m W_2m z'^(2m)/(1+(2d-1)z^2) ----------
# with z' = z/(1+(2d-1)z^2); compare with the transfer counts 'N' to order N (as polynomials in d).
z = sp.symbols('z')
den = 1 + (2 * d_ - 1) * z**2
ser = sp.Integer(0)
a_ = 2 * d_ - 1
for m in range(0, N // 2 + 1):
    # (1-z^2) * W_2m * z^(2m) * (1 + a z^2)^-(2m+1), truncated at z^N; binomial series
    k = 2 * m + 1
    inv = sum(sp.Integer((-1)**j * math.comb(k + j - 1, j)) * a_**j * z**(2 * j) for j in range(0, (N - 2 * m) // 2 + 1))
    ser += sp.expand((1 - z**2) * W[m].as_expr() * z**(2 * m) * inv)
ser = sp.Poly(sp.expand(ser), z)
L = {0: sp.Poly(1, d_, domain='QQ'), 2: sp.Poly(0, d_, domain='QQ')}
for n in range(4, N + 1, 2):
    L[n] = P('N|%d|g' % n)
for n in range(0, N + 1, 2):
    assert sp.expand(ser.coeff_monomial(z**n) - L[n].as_expr()) == 0, n
print('identity (HSS 2.13) agrees with the transfer counts L_n as polynomials in d, n <= %d' % N)

# ---------- 3. class loop counts ----------
def exact_div(p, q):
    quo, rem = sp.div(p, sp.Poly(q, d_, domain='QQ'))
    assert rem.is_zero
    return quo


def cls(n):
    S = {k: P('S|%d|%s' % (n, k)) for k in ('s0+1', 's0-1', 'g')}
    T = {k: P('T|%d|%s' % (n, k)) for k in ('s0+1', 's0-1', 's1+1', 's1-1', 'g')}
    St = S['s0+1'] + S['s0-1'] + S['g']
    Tt = T['s0+1'] + T['s0-1'] + T['s1+1'] + T['s1-1'] + T['g']
    return {
        'SS': St - S['s0-1'],                         # e = y = +e0, last step != -e0
        'ST': St - exact_div(S['g'], 2 * (d_ - 1)),    # e perpendicular to y
        'TS': Tt - T['s0-1'],                         # e = y
        'TT1': Tt - T['s1-1'],                        # e = x = +e1
        'TT2': Tt - T['s1+1'],                        # e = -x
        'TT3': Tt - exact_div(T['g'], 2 * (d_ - 2)),   # e on a new axis
    }


CL = {n: cls(n) for n in range(4, N + 1, 2)}
for n in CL:   # N_n <= L_n must hold coefficientwise? no; just check at a few d
    for c in CL[n]:
        for dv in (3, 7, 200):
            assert 0 <= CL[n][c].eval(dv) <= L[n].eval(dv)


def in_t(p, n):
    """p(d) * (t/(1-t))^n with d = 1/(2t): returns numerator polynomial in t, to be divided by (1-t)^n."""
    e = sp.expand(p.as_expr().subs(d_, 1 / (2 * t)) * t**n)
    return sp.Poly(e, t, domain='QQ')


one_m_t = sp.Poly(1 - t, t, domain='QQ')


def over_common(terms):
    """sum of num_n/(1-t)^n  ->  numerator over (1-t)^N."""
    tot = sp.Poly(0, t, domain='QQ')
    for n, num in terms:
        tot += num * one_m_t ** (N - n)
    return tot


def Cbar(extra):
    """upper bound on C(0) = sum_m p_2m(0) as a polynomial in t (valid for d >= D1, see check_tail)."""
    e = sum(sp.expand(W[m].as_expr().subs(d_, 1 / (2 * t)) * t**(2 * m)) for m in range(M + 1))
    e += 2 * sp.factorial(M + 1) * (2 * t)**(M + 1) + extra
    return sp.Poly(sp.expand(e), t, domain='QQ')


def check_tail(D1, K):
    """X(d) := sum_{m > floor(d/2)} p_2m(0) <= t^K for all d >= D1.
    p_2m <= 2 (pi d/(16 m))^(d/2); sum_{m>=m0} m^-a <= m0^-a (1 + m0/(a-1)), a = d/2,
    m0 = floor(d/2)+1 in (d/2, d/2+1]  =>  X(d) <= A (pi/8)^(d/2), A = 1 + (D1+2)/(D1-2) (decreasing in d).
    Need A (pi/8)^(d/2) (2d)^K <= 1: check at D1 (squared, rational, pi <= 355/113) and that the
    ratio d -> d+1, (pi/8)^(1/2) (1+1/d)^K, is < 1 (squared)."""
    assert M + 1 <= D1 // 2
    A = Fr(1) + Fr(D1 + 2, D1 - 2)
    r = Fr(355, 113 * 8)
    ok1 = A * A * r**D1 * Fr(2 * D1)**(2 * K) <= 1
    ok2 = r * Fr(D1 + 1, D1)**(2 * K) < 1
    return ok1 and ok2


def Wbar(K):
    """upper bounds for the six class weights, as numerators over (1-t)^N."""
    Cb = Cbar(t**K)
    # R_N = (1-2t)/(1-t) * Cbar - sum_{n<=N} L_n z^n
    tailnum = sp.Poly(1 - 2 * t, t, domain='QQ') * Cb * one_m_t ** (N - 1) \
        - over_common([(n, in_t(L[n], n)) for n in range(0, N + 1, 2)])
    out = {}
    for c in ('SS', 'ST', 'TS', 'TT1', 'TT2', 'TT3'):
        head = over_common([(0, sp.Poly(1, t, domain='QQ'))] + [(n, in_t(CL[n][c], n)) for n in range(4, N + 1, 2)])
        out[c] = head + tailnum
    return out


def dominance(G, t1):
    """G(t) >= 0 on (0, t1]: lowest coefficient positive and >= sum of |higher| * t1^(k-k0)."""
    co = [Fr(int(c.p), int(c.q)) for c in reversed(G.all_coeffs())]
    k0 = next(k for k, c in enumerate(co) if c != 0)
    rest = sum(abs(c) * t1 ** (k - k0) for k, c in enumerate(co) if k > k0)
    return co[k0] > 0 and co[k0] >= rest, k0, co[k0], rest


def uniform(D1, Cc, K=9, verbose=True, sturm=True):
    assert check_tail(D1, K), 'tail check failed'
    t1 = Fr(1, 2 * D1)
    Wb = Wbar(K)
    Cs = sp.Rational(Cc.numerator, Cc.denominator)
    q = sp.Poly(1 - t - t**2 - 3 * t**3 - Cs * t**4, t, domain='QQ')   # Gamma = (1-t)/q
    # q > 0 on (0, t1]:
    assert 1 - t1 - t1**2 - 3 * t1**3 - Cc * t1**4 > 0
    DN = one_m_t ** N
    allok = True
    for c in ('SS', 'TT1', 'TT2', 'TT3'):
        G = one_m_t * DN - Wb[c] * q            # Gamma - Wbar >= 0  <=>  (1-t)(1-t)^N - Wnum q >= 0
        ok, k0, g0, rest = dominance(G, t1)
        roots = (G.count_roots(0, sp.Rational(t1.numerator, t1.denominator)) - (1 if G.eval(0) == 0 else 0)) if sturm else -1
        allok &= ok
        if verbose:
            print('  %-4s lowest term %s t^%d, sum|higher| t1^(k-k0) = %.6g, dominance %s; Sturm roots in (0,t1]: %d'
                  % (c, g0, k0, float(rest), ok, roots))
    G = (one_m_t * DN) ** 2 - Wb['ST'] * Wb['TS'] * q * q
    ok, k0, g0, rest = dominance(G, t1)
    roots = (G.count_roots(0, sp.Rational(t1.numerator, t1.denominator)) - (1 if G.eval(0) == 0 else 0)) if sturm else -1
    allok &= ok
    if verbose:
        print('  %-4s lowest term %s t^%d, sum|higher| t1^(k-k0) = %.6g, dominance %s; Sturm roots in (0,t1]: %d'
              % ('ST*TS', g0, k0, float(rest), ok, roots))
    return allok


def C_at(dv, K=9):
    """explicit C(d) = (2d)^3 [2d-1-t-3t^2 - (2d-1)/gamma] at one d >= 200 (float of exact rationals;
    the sqrt class handled by squaring)."""
    tv = sp.Rational(1, 2 * dv)
    Wb = {c: (p.eval(tv) / (1 - tv)**N) for c, p in Wbar(K).items()}
    g2 = max([Wb[c]**2 for c in ('SS', 'TT1', 'TT2', 'TT3')] + [Wb['ST'] * Wb['TS']])
    which = [c for c in ('SS', 'TT1', 'TT2', 'TT3') if Wb[c]**2 == g2] or ['ST*TS']
    gam = sp.sqrt(g2)
    Cv = (2 * dv)**3 * (2 * dv - 1 - tv - 3 * tv**2 - (2 * dv - 1) / gam)
    return float(Cv), which[0]


if __name__ == '__main__':
    print('N = %d (exact loop counts), M = %d (exact p_2m)' % (N, M))
    # expansions of the head weights in t (tail-free part), for comparison with the journal
    Wb = Wbar(9)
    for c in Wb:
        geo = sp.Poly(sum(sp.Integer(math.comb(N + j - 1, j)) * t**j for j in range(7)), t, domain='QQ')
        co = list(reversed((Wb[c] * geo).all_coeffs()))[:7]
        s = ' + '.join('%s t^%d' % (v, i) for i, v in enumerate(co) if v != 0)
        print('  Wbar_%s = %s' % (c, s))
    import os
    if os.environ.get('EXTRA'):      # further cases, dominance test only (Sturm column prints -1 = not run)
        cases, st = ((200, Fr(183, 10)), (200, Fr(1825, 100)), (2000, Fr(181, 10)), (2000, Fr(1805, 100)), (2000, Fr(18))), False
    else:                            # the two claims of Theorem L, plus two sharper constants, with Sturm
        cases, st = ((200, Fr(19)), (2000, Fr(37, 2)), (200, Fr(187, 10)), (200, Fr(184, 10))), True
    for D1, Cc in cases:
        print('d >= %d, C = %s:' % (D1, Cc))
        r = uniform(D1, Cc, sturm=st)
        print('  => %s' % ('HOLDS' if r else 'dominance test does NOT pass'))
    if os.environ.get('EXTRA'):
        for dv in (200, 300, 500, 1000, 2000):
            print('  C(%d) = %.4f (binding class %s)' % ((dv,) + C_at(dv)))
