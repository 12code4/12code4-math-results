"""Checker's own power-series arithmetic for the truncated bound f(s) of the
lead's Entry 3 (written from the statement, before reading src/uniform.py).

A series is a list [a_0, ..., a_M] of coefficients (mpq, or sympy expressions
for the symbolic check).  Everything is truncated at degree M.

  W(s), q(s) given;  m = 1/(2s) - 1  (only ever multiplied into a series with
  zero constant term);  G(z) = (1 + q z)(1 + 2 z + q z^2)^m.
  R_k = W^k G^(k)(W)/G(W)  via the logarithmic derivatives D_k (re-derived by
  hand in notes/checker-rederivation.md).
  f = exp(log(1+qW) + m log P - 1) * corr / (q * W/s).
"""
from gmpy2 import mpq


class PS:
    def __init__(self, M, simp=None, zero=mpq(0), one=mpq(1)):
        self.M, self.simp, self.zero, self.one = M, (simp or (lambda v: v)), zero, one

    def const(self, c):
        return [c * self.one] + [self.zero] * self.M

    def var(self):
        v = [self.zero] * (self.M + 1)
        v[1] = self.one
        return v

    def add(self, a, b):
        return [self.simp(x + y) for x, y in zip(a, b)]

    def sub(self, a, b):
        return [self.simp(x - y) for x, y in zip(a, b)]

    def scal(self, c, a):
        return [self.simp(c * x) for x in a]

    def mul(self, a, b):
        out = [self.zero] * (self.M + 1)
        for i, x in enumerate(a):
            if x == 0:
                continue
            for j in range(self.M + 1 - i):
                if b[j] != 0:
                    out[i + j] = out[i + j] + x * b[j]
        return [self.simp(v) for v in out]

    def pw(self, a, n):
        out = self.const(1)
        for _ in range(n):
            out = self.mul(out, a)
        return out

    def inv(self, a):
        assert a[0] == 1, "only unit constant term is needed here"
        out = [self.zero] * (self.M + 1)
        out[0] = self.one
        for n in range(1, self.M + 1):
            acc = self.zero
            for k in range(1, n + 1):
                acc = acc + a[k] * out[n - k]
            out[n] = self.simp(-acc)
        return out

    def div(self, a, b):
        return self.mul(a, self.inv(b))

    def deriv(self, a):
        return [self.simp((k + 1) * a[k + 1]) for k in range(self.M)] + [self.zero]

    def log(self, a):
        """log of a series with constant term 1 (the top coefficient is exact too:
        b_n depends on a_0..a_n only)"""
        assert a[0] == 1
        out = [self.zero] * (self.M + 1)
        for n in range(1, self.M + 1):          # n b_n = n a_n - sum_{k=1}^{n-1} k b_k a_{n-k}
            acc = n * a[n]
            for k in range(1, n):
                acc = acc - k * out[k] * a[n - k]
            out[n] = self.simp(acc / n)
        return out

    def exp(self, a):
        assert a[0] == 0
        out = [self.zero] * (self.M + 1)
        out[0] = self.one
        for n in range(1, self.M + 1):          # n b_n = sum_{k=1}^{n} k a_k b_{n-k}
            acc = self.zero
            for k in range(1, n + 1):
                acc = acc + k * a[k] * out[n - k]
            out[n] = self.simp(acc / n)
        return out

    def mtimes(self, a):
        """(1/(2s) - 1) * a for a with zero constant term; the top coefficient
        of the result is not valid (one order is lost)"""
        assert a[0] == 0
        shifted = a[1:] + [self.zero]
        return [self.simp(x / 2 - y) for x, y in zip(shifted, a)]


def build(ps, W, q):
    """returns dict of series: f, corr, D1 (= mu), L, and W q^(-mu) - (q-1)"""
    one = ps.const(1)
    qW = ps.mul(q, W)
    opqW = ps.add(one, qW)
    x = ps.div(qW, opqW)
    W2 = ps.mul(W, W)
    qW2 = ps.mul(q, W2)
    P = ps.add(ps.add(one, ps.scal(2, W)), qW2)
    Pinv = ps.inv(P)
    pi1 = ps.mul(ps.add(ps.scal(2, W), ps.scal(2, qW2)), Pinv)
    pi2 = ps.mul(ps.scal(2, qW2), Pinv)
    x2, x3, x4 = ps.pw(x, 2), ps.pw(x, 3), ps.pw(x, 4)
    p12, p13, p14 = ps.pw(pi1, 2), ps.pw(pi1, 3), ps.pw(pi1, 4)
    D1 = ps.add(x, ps.mtimes(pi1))
    D2 = ps.add(ps.scal(-1, x2), ps.mtimes(ps.sub(pi2, p12)))
    D3 = ps.add(ps.scal(2, x3), ps.mtimes(ps.sub(ps.scal(2, p13), ps.scal(3, ps.mul(pi1, pi2)))))
    D4 = ps.add(ps.scal(-6, x4), ps.mtimes(ps.sub(ps.sub(ps.scal(12, ps.mul(p12, pi2)), ps.scal(3, ps.mul(pi2, pi2))), ps.scal(6, p14))))
    D12 = ps.mul(D1, D1)
    R2 = ps.add(D2, D12)
    R3 = ps.add(ps.add(D3, ps.scal(3, ps.mul(D1, D2))), ps.mul(D12, D1))
    R4 = ps.add(ps.add(ps.add(ps.add(D4, ps.scal(4, ps.mul(D1, D3))), ps.scal(3, ps.mul(D2, D2))),
                       ps.scal(6, ps.mul(D12, D2))), ps.mul(D12, D12))
    L = ps.log(q)
    L2 = ps.mul(L, L)
    corr = ps.add(ps.sub(one, ps.scal(mpq(1, 2), ps.mul(L, R2))),
                  ps.scal(mpq(1, 8), ps.mul(L2, ps.add(ps.add(R4, ps.scal(4, R3)), ps.scal(2, R2)))))
    expo = ps.sub(ps.add(ps.log(opqW), ps.mtimes(ps.log(P))), one)
    assert expo[0] == 0, expo[0]
    Wover_s = W[1:] + [ps.zero]                 # W/s
    f = ps.div(ps.mul(ps.exp(expo), corr), ps.mul(q, Wover_s))
    cond = ps.sub(ps.mul(W, ps.exp(ps.scal(-1, ps.mul(D1, L)))), ps.sub(q, one))
    return {"f": f, "corr": corr, "mu": D1, "L": L, "cond": cond}


def lead_series(N):
    """exact Taylor coefficients c_0..c_N of f for W = s + (9/2)s^2,
    q = 1 + s + (7/2)s^2 - 10 s^3.  Two orders of slack are carried."""
    ps = PS(N + 3)
    s = ps.var()
    s2 = ps.mul(s, s)
    W = ps.add(s, ps.scal(mpq(9, 2), s2))
    q = ps.add(ps.add(ps.add(ps.const(1), s), ps.scal(mpq(7, 2), s2)), ps.scal(-10, ps.mul(s2, s)))
    return build(ps, W, q)["f"][: N + 1]


if __name__ == "__main__":
    import sys
    N = int(sys.argv[1]) if len(sys.argv) > 1 else 8
    c = lead_series(N)
    for k, v in enumerate(c):
        print(k, v, float(v))
