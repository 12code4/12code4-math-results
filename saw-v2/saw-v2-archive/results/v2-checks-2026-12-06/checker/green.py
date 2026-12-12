"""Critical SRW lattice Green function on Z^d, high-precision floating point (mpmath).

C(x) = sum_n P_0(S_n = x) = d * int_0^inf prod_i e^{-u} I_{|x_i|}(u) du   (d >= 3).

Method (own implementation, not the producer's): composite Gauss-Legendre on [0,1],[1,2],
[2,4],...,[2^(J-1),2^J] with shared nodes for all x, plus the tail int_{2^J}^inf evaluated
term-by-term from the Hankel asymptotic expansion
   e^{-u} I_n(u) ~ (2 pi u)^{-1/2} sum_k (-1)^k a_k(n) u^{-k},
   a_k(n) = prod_{j=1..k} (4n^2-(2j-1)^2) / (k! 8^k).
The error is estimated by comparing two node counts; nothing here is interval-rigorous.

Also subcritical C_0(x; z') = int_0^inf e^{-t} prod_i I_{|x_i|}(2 z' t) dt (2 d z' < 1).
"""
import mpmath
from mpmath import mp, mpf


def gl_nodes(n):
    """Gauss-Legendre nodes/weights on [-1,1] with n points (Newton on Legendre P_n)."""
    xs, ws = [], []
    for i in range(1, n + 1):
        x = mpmath.cos(mp.pi * (i - mpf(1) / 4) / (n + mpf(1) / 2))
        for _ in range(100):
            p0, p1 = mpf(1), x
            for j in range(2, n + 1):
                p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
            dp = n * (x * p1 - p0) / (x * x - 1)
            dx = p1 / dp
            x -= dx
            if abs(dx) < mpf(10) ** (-mp.dps - 5):
                break
        p0, p1 = mpf(1), x
        for j in range(2, n + 1):
            p0, p1 = p1, ((2 * j - 1) * x * p1 - (j - 1) * p0) / j
        dp = n * (x * p1 - p0) / (x * x - 1)
        xs.append(x)
        ws.append(2 / ((1 - x * x) * dp * dp))
    return xs, ws


class Green:
    def __init__(self, d, nmax, J=24, nodes=48, M=8, dps=34):
        mp.dps = dps
        self.d, self.nmax, self.J, self.M = d, nmax, J, M
        gx, gw = gl_nodes(nodes)
        U, Wt = [], []
        segs = [(mpf(0), mpf(1))] + [(mpf(2) ** j, mpf(2) ** (j + 1)) for j in range(J)]
        for a, b in segs:
            h = (b - a) / 2
            for x, w in zip(gx, gw):
                U.append(a + h * (x + 1)); Wt.append(h * w)
        self.U, self.Wt = U, Wt
        # f[n][i] = e^{-u_i} I_n(u_i)
        self.f = [[mpmath.besseli(n, u) * mpmath.exp(-u) for u in U] for n in range(nmax + 1)]
        self.T = mpf(2) ** J
        self.a = [[self._ak(n, kk) for kk in range(M + 1)] for n in range(nmax + 1)]
        self.cache = {}

    @staticmethod
    def _ak(n, k):
        r = mpf(1)
        for j in range(1, k + 1):
            r *= (4 * n * n - (2 * j - 1) ** 2)
        return r / (mpmath.factorial(k) * mpf(8) ** k)

    def C(self, x):
        key = tuple(sorted(abs(int(c)) for c in x))
        if key in self.cache:
            return self.cache[key]
        d = self.d
        assert len(key) == d and key[-1] <= self.nmax
        # [0,T]
        s = mpf(0)
        rows = [self.f[n] for n in key]
        for i, w in enumerate(self.Wt):
            prod = w
            for r in rows:
                prod *= r[i]
            s += prod
        # tail: product of the series in t = 1/u
        poly = [mpf(1)] + [mpf(0)] * self.M
        for n in key:
            ser = [(-1) ** kk * self.a[n][kk] for kk in range(self.M + 1)]
            new = [mpf(0)] * (self.M + 1)
            for i in range(self.M + 1):
                if poly[i] == 0:
                    continue
                for j in range(self.M + 1 - i):
                    new[i + j] += poly[i] * ser[j]
            poly = new
        tail = mpf(0)
        T = self.T
        for m in range(self.M + 1):
            tail += poly[m] * T ** (1 - mpf(d) / 2 - m) / (mpf(d) / 2 + m - 1)
        tail *= (2 * mp.pi) ** (-mpf(d) / 2)
        val = d * (s + tail)
        self.cache[key] = val
        return val


def C_sub(x, zp):
    """subcritical SRW generating function sum_n zp^n #{walks 0->x of length n}."""
    x = [abs(int(c)) for c in x]
    f = lambda t: mpmath.exp(-t) * mpmath.fprod(mpmath.besseli(n, 2 * zp * t) for n in x)
    return mpmath.quad(f, [0, 5, 20, 60, 150, 400, mpmath.inf])
