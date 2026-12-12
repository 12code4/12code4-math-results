# Fresh referee (2026-12-05): own checker of row X6C (V(P) = empty, k <= n; S40, notes/lower060-claude-2026-12-04.md s4),
# written from the note's statement (X6C) only; no line of lower060/x6c.py or half/x6c_everyB.py.
#   side: tau0^2 >= 2n, m0 <= tau0 (exact);
#   (A) max_{t in {tau0, m0}} n (A^2/t^2 + A^2 t/M0) + max(0, 1 - A/t - A t^2/M0)/T < 1;
#   (B) (1/T)(1 + 3 M1/(2n (M1^(1/3) - 1)^2)/(1 - w'(M0)) + A M1/(2 n^2)) < 1, M1 = n^2;
#   (C2) Yh = T n A; theta = Psi0(Yh)/(2 M0) < 1; G(u) = sqrt(M0) u - Yh u^3/(2 sqrt M0) + u^5/(2 sqrt M0) - Yh/2 - u^2/2 >= 0
#        on [sqrt m0, sqrt min(tau0, Yh/2)]; if tau0 <= Yh/2: sqrt(M0 tau0)(1 - theta) - Yh/2 - tau0/2 >= 0.
#   A = 1 + eta(M0), eta = min(1/sigma, X/(1-X)), sigma = sqrt(M0/n), X = M0^(-1/3);
#   w' = min(((1 + 1/sigma)/M0)^(1/3), 1/(M0^(1/3) - 1)).
# T grid 1.10..4.50 step 0.01.  usage: x6c_ref.py c sweep lo hi | c failcert n | c list n1,n2,...
import sys, os, math, time
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ivl import Iv, iv_q, isqrt_iv, cbrt_q, imin, imax
TG = [F(i, 100) for i in range(110, 451)]

def cbrt_iv(x):
    return Iv(cbrt_q(F(x.lo)).lo, cbrt_q(F(x.hi)).hi)

class X6C:
    def __init__(self, c, n):
        self.n = n; M = F(c) * n * n; self.M = M; self.tau = M / (2 * n)
        self.Mi = iv_q(M); self.m0 = cbrt_q(M); self.sM = isqrt_iv(self.Mi)
        sig = isqrt_iv(iv_q(M / n)); X = 1 / self.m0
        self.A = 1 + imin(1 / sig, X / (1 - X))
        w1 = cbrt_iv((1 + 1 / sig) / self.Mi); w2 = 1 / (self.m0 - 1)
        self.w = imin(w1, w2)
        self.side = (self.tau ** 2 >= 2 * n) and (M <= self.tau ** 3)
        M1 = F(n * n); c1 = cbrt_q(M1)
        self.Bconst = 1 + 3 * iv_q(M1) / (2 * n * (c1 - 1).sq()) / (1 - self.w) + self.A * iv_q(M1) / (2 * n * n)
        # (A) parts per t
        self.Apart = []
        for t in (iv_q(self.tau), self.m0):
            a = n * (self.A.sq() / t.sq() + self.A.sq() * t / self.Mi)
            b = 1 - self.A / t - self.A * t.sq() / self.Mi
            self.Apart.append((a, b))

    def caseA(self, T, fail=False):
        X = iv_q(1 / F(T))
        vals = [a + imax(b, 0.0) * X for a, b in self.Apart]
        if not fail: return max(v.hi for v in vals) < 1
        return max(v.lo for v in vals) >= 1
    def caseB(self, T, fail=False):
        v = self.Bconst * iv_q(1 / F(T))
        return v.hi < 1 if not fail else v.lo >= 1

    def _psi(self, Z, up=True):
        tau = self.tau; z = Iv(max(Z.hi if up else Z.lo, 0.0))
        if (z - 2 * tau).hi <= 0: v = z * z / 4
        elif (z - 2 * tau).lo >= 0: v = tau * (z - tau)
        else: v = (z * z / 4) if up else tau * (z - tau)
        return v.hi if up else max(0.0, v.lo)

    def _G(self, u, Yh, lower):
        """bound of G on a point/interval u = Iv(a, z): lower bound (monotone terms) or upper bound."""
        sM = self.sM
        if lower:
            a, z = Iv(u.lo), Iv(u.hi)
            return (Iv(sM.lo) * a - Iv(Yh.hi) * z * z * z / (2 * Iv(sM.lo)) + a * a * a * a * a / (2 * Iv(sM.hi)) - Iv(Yh.hi) / 2 - z * z / 2).lo
        x = Iv(u.lo)
        return (Iv(sM.hi) * x - Iv(Yh.lo) * x * x * x / (2 * Iv(sM.hi)) + x * x * x * x * x / (2 * Iv(sM.lo)) - Iv(Yh.lo) / 2 - x * x / 2).hi

    def caseC2(self, T, fail=False):
        Yh = F(T) * self.n * self.A; tau = self.tau
        th_up = (Iv(self._psi(Yh, True)) / (2 * self.Mi)).hi
        th_lo = (Iv(self._psi(Yh, False)) / (2 * self.Mi)).lo
        if fail and th_lo >= 1: return True
        if not fail and th_up >= 1: return False
        uh2 = imin(iv_q(tau), Yh / 2)
        if not fail:
            if uh2.hi >= self.m0.lo:
                st = [(isqrt_iv(self.m0).lo, isqrt_iv(uh2).hi)]; it = 0
                while st:
                    a, z = st.pop(); it += 1
                    if it > 50000: return False
                    if self._G(Iv(a, z), Yh, True) >= 0: continue
                    if z - a < 1e-12 * z: return False
                    m = (a + z) / 2
                    if self._G(Iv(m), Yh, False) < 0: return False
                    st += [(m, z), (a, m)]
            if (Yh / 2 - tau).hi >= 0:
                g = self.sM * isqrt_iv(iv_q(tau)) * (1 - Iv(th_up)) - Yh / 2 - iv_q(tau) / 2
                if g.lo < 0: return False
            return True
        else:
            if uh2.lo >= self.m0.hi:
                ul, uh = isqrt_iv(self.m0).hi, isqrt_iv(uh2).lo
                for k in range(801):
                    u = ul + (uh - ul) * k / 800
                    if ul <= u <= uh and self._G(Iv(u), Yh, False) < 0: return True
            if (Yh / 2 - tau).lo >= 0:
                g = self.sM * isqrt_iv(iv_q(tau)) * (1 - Iv(th_lo)) - Yh / 2 - iv_q(tau) / 2
                if g.hi < 0: return True
            return False

    def passes(self):
        if not self.side: return None
        for T in TG:
            if self.caseA(T) and self.caseB(T) and self.caseC2(T): return T
        return None
    def failcert(self):
        if not self.side: return True
        return all(self.caseA(T, True) or self.caseB(T, True) or self.caseC2(T, True) for T in TG)

if __name__ == '__main__':
    c = F(sys.argv[1]); cmd = sys.argv[2]; t0 = time.time()
    if cmd == 'sweep':
        lo, hi = int(sys.argv[3]), int(sys.argv[4]); bad = []; Ts = {}
        for n in range(lo, hi + 1):
            T = X6C(c, n).passes()
            if T is None: bad.append(n)
            else: Ts[T] = Ts.get(T, 0) + 1
        print('X6C(ref) c=%s every n in [%d, %d]: not certified %d n, last %s, list tail %s; T used %s; %.0f s'
              % (c, lo, hi, len(bad), max(bad) if bad else None, bad[-10:], {str(k): v for k, v in sorted(Ts.items())}, time.time() - t0), flush=True)
    elif cmd == 'failcert':
        n = int(sys.argv[3]); x = X6C(c, n)
        nA = sum(1 for T in TG if x.caseA(T, True)); nB = sum(1 for T in TG if x.caseB(T, True)); nC = sum(1 for T in TG if x.caseC2(T, True))
        print('X6C(ref) c=%s n=%d: side %s; every T in 1.10..4.50 certified failing: %s (A fails at %d T, B at %d, C2 at %d of %d); %.1f s'
              % (c, n, x.side, x.failcert(), nA, nB, nC, len(TG), time.time() - t0), flush=True)
# (appended) list mode: python3 x6c_ref.py c list n1,n2,...
if __name__ == '__main__' and sys.argv[2] == 'list':
    ns = [int(x) for x in sys.argv[3].split(',')]
    bad = [n for n in ns if X6C(c, n).passes() is None]
    print('X6C(ref) c=%s n in %s: not certified %s; %.0f s' % (c, ns, bad if bad else 'none', time.time() - t0), flush=True)
