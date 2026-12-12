"""c3_taylor.py -- claim C3: exact Taylor coefficients of f at s = 0.

Two independent exact computations (referee's own, blind to src/uniform.py, src/series.py
was seen but uses other parameters and the Bell-polynomial route):
  (1) exact rational power series (python-flint fmpq_series), R_k from the expansion
      G(W(1+t))/G(W) = (1+at)(1+bt+ct^2)^m (refcore.series_f);
  (2) sympy: G^(k) by direct symbolic differentiation of (1+qz)(1+2z+qz^2)^m in z with
      symbolic m, then substitution z=W(s), q=q(s), m=1/(2s)-1 and a series in s.
Run:  python3 c3_taylor.py        (about 5 s)
"""
import sympy as sp
from refcore import series_f, Q, fl


def sympy_coeffs(N=6):
    s, z, m, qs = sp.symbols('s z m q')
    G = (1 + qs * z) * (1 + 2 * z + qs * z ** 2) ** m
    Ws = s + sp.Rational(9, 2) * s ** 2
    qv = 1 + s + sp.Rational(7, 2) * s ** 2 - 10 * s ** 3
    ms = 1 / (2 * s) - 1
    sub = {z: Ws, qs: qv, m: ms}
    R = {}
    for k in (2, 3, 4):
        Rk = sp.simplify(z ** k * sp.diff(G, z, k) / G)      # rational in z, q; polynomial in m
        R[k] = sp.series(sp.together(Rk.subs(sub)), s, 0, N).removeO()
    L = sp.series(sp.log(qv), s, 0, N).removeO()
    corr = sp.expand(1 - L / 2 * R[2] + L ** 2 / 8 * (R[4] + 4 * R[3] + 2 * R[2]))
    P = 1 + 2 * Ws + qv * Ws ** 2
    mlogP = sp.expand(sp.series(ms * sp.log(P), s, 0, N).removeO())
    E = sp.series(sp.exp(mlogP - 1), s, 0, N).removeO()       # P^m / e
    pref = sp.series((1 + qv * Ws) / ((1 + sp.Rational(9, 2) * s) * qv), s, 0, N).removeO()
    f = sp.series(sp.expand(pref * E * corr), s, 0, N).removeO()
    return [f.coeff(s, k) for k in range(N)]


if __name__ == '__main__':
    N = 8
    c_flint = series_f(N)
    print('method 1 (fmpq_series): c_0..c_%d =' % (N - 1), ', '.join(str(x) for x in c_flint))
    c_sym = sympy_coeffs(6)
    print('method 2 (sympy, direct differentiation): c_0..c_5 =', ', '.join(str(x) for x in c_sym))
    assert all(Q(int(sp.numer(c_sym[k])), int(sp.denom(c_sym[k]))) == c_flint[k] for k in range(6))
    claim = [Q(1), Q(-3), Q(53, 24), Q(189, 16)]
    assert c_flint[:4] == claim
    print('C3: c_0..c_3 = 1, -3, 53/24, 189/16 confirmed exactly by both methods; '
          'c_4 = %s = %.6f' % (c_flint[4], fl(c_flint[4])))
