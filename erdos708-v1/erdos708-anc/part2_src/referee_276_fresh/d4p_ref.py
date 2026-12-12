#!/usr/bin/env python3
"""Referee 276 (fresh): own implementation of row D4P (q = 4, k <= n + 3) at M0 = c n^2.

Written from the notes only (S30 band070 §3.2-3.3: C1Q, C2J; S36 d4l §1.3: q = 4 constants;
S38 d4low §3: pieces, (E), options alpha/beta; S44 half §3.1-3.2: k_max = n + 3, (P5)).
No code of dqp_A.py / dqp_B.py / dqpf.py / d4p_A.py / d4p_B.py is used.

Certification is in exact rational interval arithmetic (ri.py).  Floats are used only to
propose grid points (T, lambda); every reported PASS / FAIL is decided by ri.py.

Usage:
  d4p_ref.py pass  c n D table           -> certify every piece (PASS) or list failing pieces
  d4p_ref.py fail  c n D table j         -> certify that piece j fails at every grid point
  d4p_ref.py scan  c n1 n2 D table       -> pass mode for every n in [n1, n2]
"""
import sys
import time
from fractions import Fraction as F
from math import sqrt

from ri import I, isqrt_I, icbrt_I, imin, imax

Q = 4
DMIN = F(8, 35)
UU = 16
EE = 15
KAP = 9
CV = F(3, 2)
K1, K0 = F(71, 20), 14
C4 = F(6, 7)
TGRID = [F(150 + i, 100) for i in range(301)]          # 1.50 .. 4.50
LGRID = [F(i, 8) for i in range(8, -1, -1)]            # 1, 7/8, ..., 0
SUB = 2
# k <= n + KEX: KEX = 3 for the c <= 1/2 tree (S44, LOC_3), KEX = 1 for S38's row at c > 1/2 (S30 split, D <= 1)
import os
KEX = int(os.environ.get("KEX", "3"))


# ---------------------------------------------------------------- float point-intervals
class FI:
    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi=None):
        self.lo = float(lo)
        self.hi = float(lo if hi is None else hi)

    def _w(o):
        return o if isinstance(o, FI) else FI(o)

    def __add__(a, b):
        b = FI._w(b); return FI(a.lo + b.lo, a.hi + b.hi)
    __radd__ = __add__

    def __neg__(a):
        return FI(-a.hi, -a.lo)

    def __sub__(a, b):
        b = FI._w(b); return FI(a.lo - b.hi, a.hi - b.lo)

    def __rsub__(a, b):
        return FI._w(b) - a

    def __mul__(a, b):
        b = FI._w(b)
        p = (a.lo * b.lo, a.lo * b.hi, a.hi * b.lo, a.hi * b.hi)
        return FI(min(p), max(p))
    __rmul__ = __mul__

    def __truediv__(a, b):
        b = FI._w(b)
        return a * FI(1 / b.hi, 1 / b.lo)

    def __rtruediv__(a, b):
        return FI._w(b) / a

    def pw(a, k):
        return FI(a.lo ** k, a.hi ** k)


class RB:   # rational backend
    T = I
    c = staticmethod(I.c)
    sqrt = staticmethod(isqrt_I)
    cbrt = staticmethod(icbrt_I)
    mn = staticmethod(imin)
    mx = staticmethod(imax)
    exact = True


class FB:   # float backend (search only)
    T = FI
    c = staticmethod(lambda x: FI(float(x)))
    sqrt = staticmethod(lambda a: FI(sqrt(a.lo), sqrt(a.hi)))
    cbrt = staticmethod(lambda a: FI(a.lo ** (1 / 3), a.hi ** (1 / 3)))
    mn = staticmethod(lambda a, b: FI(min(a.lo, b.lo), min(a.hi, b.hi)))
    mx = staticmethod(lambda a, b: FI(max(a.lo, b.lo), max(a.hi, b.hi)))
    exact = False


def load_table(path):
    """rho4 on the grid s = 4 + j/200 (exact Fractions), keyed by s.  'file@7' keeps only s <= 7
    (above the kept range rho = c4 = 6/7, as in S38/S44)."""
    smax = None
    if "@" in path:
        path, smax = path.split("@")
        smax = F(smax)
    tab = {}
    for line in open(path):
        if line.startswith("#") or not line.strip():
            continue
        f = line.split()
        if smax is None or F(f[0]) <= smax:
            tab[F(f[0])] = F(f[1])
    return tab


def rho4(tab, s):
    smax = max(tab)
    if s > smax:
        return C4
    assert s in tab, s
    return tab[s]


# ---------------------------------------------------------------- per-n data
class Row:
    def __init__(self, c, n, D, tab, B):
        self.c, self.n, self.D, self.tab, self.B = F(c), n, D, tab, B
        M = self.c * n * n
        self.M = M
        self.kmax = n + KEX
        self.yo = M / (2 * n - 1)
        self.tau = M / (2 * n)
        Mi = B.c(M)
        self.Mi = Mi
        self.m0 = B.cbrt(Mi)
        self.sqM = B.sqrt(Mi)
        sigma = B.sqrt(Mi / self.kmax)
        X = 1 / self.m0
        eta = B.mn(1 / sigma, X / (1 - X))
        self.A = 1 + eta
        self.klo_win = K1 * self.yo - K0

    def Y(self, j):
        return (4 + F(j, self.D)) * self.yo

    def rho(self, j):
        return rho4(self.tab, 4 + F(j + 1, self.D))

    def npieces(self):
        cap = F(7, 4) * (self.kmax + KAP)
        j = 0
        while self.Y(j) < cap:
            j += 1
        return j          # pieces 0..j-1 ; pieces >= j are empty by (E) with rho <= c4

    def klo(self, j):
        r = self.rho(j)
        return max(self.klo_win, (1 - r / 2) * self.Y(j) - 9)

    def empty(self, j):
        return self.klo(j) >= self.kmax

    def p5(self, j):       # exact
        n = self.n
        return 2 * n * self.rho(j) <= self.Y(j) * (2 - F(2 * n - 1, 2 * n * Q))

    def S_ok(self, j):     # (S): m0 <= d, A <= 2   (certified, rational)
        d = self.Y(j) - Q
        return self.m0.hi <= d and self.A.hi <= 2

    # ---- Case 1 coefficients for branch t (interval), lower end y_m = Y_j
    def c1coef(self, j, t):
        B = self.B
        A, M = self.A, self.Mi
        ym = B.c(self.Y(j))
        d = ym - Q
        c0 = A * A / (t * t) + A * A * t / M
        c1 = 1 - 2 * d * A * A / (t * t) + (2 * Q - 1) * A / t + A * t * (2 * ym - t - 2 * d * A) / M
        c2 = A * A * d * d / (t * t) - (2 * Q - 1) * A * d / t + Q * (Q - 1) + A * d * t * (A * d - 2 * ym + t) / M
        return c0, c1, c2

    def c1_funcs(self, j):
        """list of (branch, list of options); each option = function k -> (a, b, cc) with f = a + b x + cc x^2."""
        B = self.B
        r = self.rho(j)
        Yj, Yj1 = self.Y(j), self.Y(j + 1)
        tau = B.c(self.tau)
        c0, c1, c2 = self.c1coef(j, tau)
        Vt = B.c(r * Yj)
        tau_opt = lambda k, c0=c0, c1=c1, c2=c2: (c0 * k, c1, (c2 + Vt) / k)
        d0, d1, d2 = self.c1coef(j, self.m0)
        alpha = lambda k: (d0 * k, d1, d2 / k + CV * (1 + F(KAP) / k))
        beta = lambda k: (d0 * k, d1, (d2 + B.c(r * Yj1)) / k)
        return [("tau", [tau_opt]), ("m0", [alpha, beta])]

    # sup of a + b x + c x^2 over x in [0, X] using upper coefficients
    @staticmethod
    def supq(a, b, cc, X):
        A_, B_, C_ = a.hi, b.hi, cc.hi
        vals = [A_, A_ + B_ * X + C_ * X * X]
        if C_ < 0:
            xv = -B_ / (2 * C_)
            if 0 < xv < X:
                vals.append(A_ + B_ * xv + C_ * xv * xv)
        return max(vals)

    def c1_pass(self, j, T):
        X = 1 / F(T) if self.B.exact else 1 / float(T)
        ks = [self.klo(j), F(self.kmax)]
        if not self.B.exact:
            ks = [float(k) for k in ks]
        for name, opts in self.c1_funcs(j):
            ok_any = False
            for opt in opts:
                ok = all(self.supq(*opt(self.B.c(k)), X) < 1 for k in ks)
                if ok:
                    ok_any = True
                    break
            if not ok_any:
                return False
        return True

    # ---- Case 2
    def psi(self, z):   # z: number (upper or lower end), tau exact; nondecreasing in z >= 0
        tau = self.tau if self.B.exact else float(self.tau)
        return tau * (z - tau) if z >= 2 * tau else z * z / 4

    def c2_params(self, T, lam):
        lam = F(lam)
        dl = lam + (1 - lam) * DMIN
        rp = lam / dl
        E = lam * (1 + Q) + (1 - lam) * (EE + 1)
        U = lam + (1 - lam) * UU
        b = E - U / 2
        return dl, rp, E, U, b

    def c2_range(self, j, T):
        r = self.rho(j)
        top = min(self.Y(j + 1), (self.kmax + 9) / (1 - r / 2), F(T) * self.kmax + Q)
        return self.Y(j), top

    def G_lower(self, p, q, Y, Z, dl, U, b):
        """lower bound of G(u; Y, Z) on u in [p, q], 0 < p <= q; Y, Z intervals; numbers p, q."""
        sM = self.sqM
        return (dl * sM.lo * p - dl * Z.hi * q ** 3 / (2 * sM.lo) + dl * p ** 5 / (2 * sM.hi)
                - U / 2 * Y.hi - b * q * q)

    def G_nonneg(self, ulo, uhi, Y, Z, dl, U, b, depth=0, maxdepth=22):
        stack = [(ulo, uhi, 0)]
        while stack:
            p, q, dp = stack.pop()
            if self.G_lower(p, q, Y, Z, dl, U, b) >= 0:
                continue
            if dp >= maxdepth:
                return False
            m = (p + q) / 2
            stack.append((p, m, dp + 1))
            stack.append((m, q, dp + 1))
        return True

    def c2_pass(self, j, T, lam):
        B = self.B
        ex = B.exact
        cv = (lambda x: F(x)) if ex else (lambda x: float(x))
        dl, rp, E, U, b = self.c2_params(T, lam)
        dl, rp, E, U, b = cv(dl), cv(rp), cv(E), cv(U), cv(b)
        lo, top = self.c2_range(j, T)
        if top <= lo:
            return True
        A, M = self.A, self.Mi
        Tk = cv(F(T) * self.kmax + Q)
        tau = cv(self.tau)
        Mx = cv(self.M)
        m0 = self.m0
        for i in range(SUB):
            ya = cv(lo + (top - lo) * F(i, SUB))
            yb = cv(lo + (top - lo) * F(i + 1, SUB))
            Ya = A * (Tk - ya)
            Yb = A * (Tk - yb)
            if Ya.hi <= m0.lo:       # certified Ybar(y_a) <= m0 : no big class possible
                continue
            Za = Ya + 2 * rp * ya
            Zb = Yb + 2 * rp * yb
            # (i)
            if not self.psi(max(Za.hi, Zb.hi)) / (2 * Mx) < 1:
                return False
            # (ii)
            yh_hi = min(tau, Ya.hi)
            f2 = 1 - rp * yh_hi * yb / Mx
            sq = B.sqrt(B.c(Mx / yh_hi) if ex else FI(Mx / yh_hi))
            lhs = dl * (sq.lo * f2 if f2 >= 0 else sq.hi * f2)
            if not lhs >= E:
                return False
            # (iii)
            umax2_hi = min(tau, Ya.hi / 2)
            if umax2_hi >= m0.lo:
                ulo = B.sqrt(m0).lo
                uhi = B.sqrt(B.c(umax2_hi) if ex else FI(umax2_hi)).hi
                for (Yy, Zz) in ((Ya, Za), (Yb, Zb)):
                    if not self.G_nonneg(ulo, uhi, Yy, Zz, dl, U, b, maxdepth=22 if ex else 16):
                        return False
            # (iv)
            if Ya.hi / 2 >= tau:
                st = B.sqrt(B.c(Mx * tau) if ex else FI(Mx * tau))
                for (Yy, Zz) in ((Ya, Za), (Yb, Zb)):
                    fac = 1 - self.psi(Zz.hi) / (2 * Mx)
                    val = dl * (fac * st.lo if fac >= 0 else fac * st.hi) - U / 2 * Yy.hi - b * tau
                    if not val >= 0:
                        return False
        return True

    # ---------------------------------------------------------- failure certificates (rational)
    def c1_fail(self, j, T):
        """certified: C1_j fails at T (some branch has every option failing)."""
        assert self.B.exact
        X = 1 / F(T)
        ks = [self.klo(j), F(self.kmax)]
        for name, opts in self.c1_funcs(j):
            all_fail = True
            for opt in opts:
                fails = False
                for k in ks:
                    a, b, cc = opt(I.c(k))
                    # lower bound of f at candidate points (x >= 0)
                    cands = [F(0), X]
                    bm = (b.lo + b.hi) / 2
                    cm = (cc.lo + cc.hi) / 2
                    if cm < 0:
                        xv = -bm / (2 * cm)
                        if 0 < xv < X:
                            cands.append(xv)
                    for x in cands:
                        lo = a.lo + (b.lo * x) + (cc.lo * x * x)
                        if lo >= 1:
                            fails = True
                            break
                    if fails:
                        break
                if not fails:
                    all_fail = False
                    break
            if all_fail:
                return True
        return False

    def G_upper_at(self, u, Y, Z, dl, U, b):
        sM = self.sqM
        return (dl * sM.hi * u - dl * Z.lo * u ** 3 / (2 * sM.hi) + dl * u ** 5 / (2 * sM.lo)
                - U / 2 * Y.lo - b * u * u)

    def c2_fail(self, j, T, lam):
        """certified: some sub-piece is active and one of (i)-(iv) is violated."""
        dl, rp, E, U, b = self.c2_params(T, lam)
        lo, top = self.c2_range(j, T)
        if top <= lo:
            return False
        A = self.A
        Tk = F(T) * self.kmax + Q
        tau, Mx, m0 = self.tau, self.M, self.m0
        for i in range(SUB):
            ya = lo + (top - lo) * F(i, SUB)
            yb = lo + (top - lo) * F(i + 1, SUB)
            Ya = A * (Tk - ya)
            Yb = A * (Tk - yb)
            if not Ya.lo > m0.hi:
                continue
            Za = Ya + 2 * rp * ya
            Zb = Yb + 2 * rp * yb
            if self.psi(max(Za.lo, Zb.lo)) / (2 * Mx) >= 1:
                return "i"
            yh = I.c(tau) if tau <= Ya.lo else (Ya if Ya.hi < tau else None)
            if yh is not None:
                sq = isqrt_I(I.c(Mx) / yh)
                val = dl * sq * (1 - rp * yh * yb / Mx)
                if val.hi < E:
                    return "ii"
            umax2 = min(F(tau), Ya.lo / 2)          # certified lower bound of min(tau, Ybar(ya)/2)
            if umax2 >= m0.hi:
                # candidate u values: grid in [sqrt(m0), sqrt(umax2)]
                u0 = isqrt_I(m0).hi
                u1 = isqrt_I(I.c(umax2)).lo
                if u0 <= u1:
                    NS = 400
                    for (Yy, Zz) in ((Ya, Za), (Yb, Zb)):
                        for s in range(NS + 1):
                            u = u0 + (u1 - u0) * F(s, NS)
                            if self.G_upper_at(u, Yy, Zz, dl, U, b) < 0:
                                return "iii"
            if Ya.lo / 2 >= tau:
                st = isqrt_I(I.c(Mx * tau))
                for (Yy, Zz) in ((Ya, Za), (Yb, Zb)):
                    fac = 1 - self.psi(Zz.lo) / (2 * Mx)
                    val = dl * (fac * st.hi if fac >= 0 else fac * st.lo) - U / 2 * Yy.lo - b * tau
                    if val < 0:
                        return "iv"
        return False


# ---------------------------------------------------------------- drivers
def certify_piece(rowF, rowR, j):
    """returns ('E',) or ('C', T, lam) certified, or None."""
    if rowR.empty(j):
        return ("E",)
    if not rowR.p5(j) or not rowR.S_ok(j):
        return None
    # least T with float C1 pass (C1 monotone in T)
    lo, hi = 0, len(TGRID) - 1
    if not rowF.c1_pass(j, TGRID[hi]):
        return None
    while lo < hi:
        mid = (lo + hi) // 2
        if rowF.c1_pass(j, TGRID[mid]):
            hi = mid
        else:
            lo = mid + 1
    t1 = max(0, lo - 1)
    for ti in range(t1, len(TGRID)):
        T = TGRID[ti]
        if not rowF.c1_pass(j, T):
            continue
        for lam in LGRID:
            if rowF.c2_pass(j, T, lam):
                if rowR.c1_pass(j, T) and rowR.c2_pass(j, T, lam):
                    return ("C", T, lam)
        # quick stop: if no lambda passes at several consecutive T above t1, give up
        if ti > t1 + 40:
            break
    return None


def run_pass(c, n, D, tab, verbose=False):
    t0 = time.time()
    rowF = Row(c, n, D, tab, FB)
    rowR = Row(c, n, D, tab, RB)
    npc = rowR.npieces()
    ne = nc = 0
    bad = []
    for j in range(npc):
        r = certify_piece(rowF, rowR, j)
        if r is None:
            bad.append(j)
        elif r[0] == "E":
            ne += 1
        else:
            nc += 1
    dt = time.time() - t0
    st = "PASS" if not bad else "NOTCERT"
    print(f"kmax=n+{KEX} c={c} n={n} D={D} pieces={npc} empty={ne} cert={nc} uncert={len(bad)} {st} "
          f"badpieces={bad[:12]}{'...' if len(bad) > 12 else ''} t={dt:.1f}s", flush=True)
    return not bad, bad


def run_fail(c, n, D, tab, j):
    t0 = time.time()
    row = Row(c, n, D, tab, RB)
    if row.empty(j):
        print(f"c={c} n={n} piece {j}: EMPTY, cannot fail"); return False
    if not row.p5(j):
        print(f"c={c} n={n} piece {j}: (P5) fails -> FAIL certified"); return True
    if not row.S_ok(j):
        print(f"c={c} n={n} piece {j}: (S) fails -> FAIL certified"); return True
    nfail1 = nfail2 = 0
    und = []
    why = {}
    for T in TGRID:
        if row.c1_fail(j, T):
            nfail1 += len(LGRID)
            continue
        for lam in LGRID:
            w = row.c2_fail(j, T, lam)
            if w:
                nfail2 += 1
                why[w] = why.get(w, 0) + 1
            else:
                und.append((T, lam))
    s = 4 + F(j, D)
    print(f"kmax=n+{KEX} c={c} n={n} piece {j} s=[{float(s):.4f},{float(s + F(1, D)):.4f}] rho={row.rho(j)}: "
          f"grid points {len(TGRID) * len(LGRID)}, C1-fail {nfail1}, C2-fail {nfail2}, undecided {len(und)} "
          f"{'FAIL certified at every grid point' if not und else 'NOT a certified failure'} "
          f"t={time.time() - t0:.1f}s C2 reasons {why}", flush=True)
    if und:
        print("  undecided sample:", [(str(T), str(l)) for T, l in und[:10]])
    return not und


def main():
    mode = sys.argv[1]
    c = F(sys.argv[2])
    if mode == "pass":
        n, D, tab = int(sys.argv[3]), int(sys.argv[4]), load_table(sys.argv[5])
        run_pass(c, n, D, tab)
    elif mode == "fail":
        n, D, tab, j = int(sys.argv[3]), int(sys.argv[4]), load_table(sys.argv[5]), int(sys.argv[6])
        run_fail(c, n, D, tab, j)
    elif mode == "scan":
        n1, n2, D, tab = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), load_table(sys.argv[6])
        for n in range(n1, n2 + 1):
            run_pass(c, n, D, tab)
    elif mode == "list":
        D, tab = int(sys.argv[3]), load_table(sys.argv[4])
        for n in map(int, sys.argv[5].split(",")):
            run_pass(c, n, D, tab)


if __name__ == "__main__":
    main()
