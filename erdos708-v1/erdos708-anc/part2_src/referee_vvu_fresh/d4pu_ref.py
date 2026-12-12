# Fresh referee (2026-12-05): own implementation of row D4P with the Lemma VVu union count ("D4P-VVu").
# Written from the notes only (band070 s3.2-3.3 = S30's C1Q/C2J; d4low s2-3 = S38's D4P; half s3 = (P5) and
# k <= n + 3; vvu note s5 = where the union count enters).  No line of dqp_*/d4p_*/dqpu_*/d4pu_* is imported or copied.
# Rigorous arithmetic: exact Fractions wherever the quantity is rational (M0, tau, y_o, piece ends, rho_j, u_j, k_lo,
# emptiness, (P5), Case-2 sub-piece ends), outward-rounded double intervals (ivl.py) for sqrt / cube roots.
# A plain-float search proposes (T, lam) per piece; every PASS is then certified with intervals.
#
# Row (q = 4, m' = 4 minimal small values V, k <= k_max = n + KEX):
#   pieces [Y_j, Y_{j+1}), Y_j = (4 + j H) y_o(M0), rho_j = rho4(s_{j+1}) (6/7 above the table), u_j = u4(s_{j+1})
#   (no union term above the table); pieces while Y_j < (7/4)(k_max + 9).
#   k_lo_j = max((71/20) y_o - 14, y_o, (1 - rho_j/2) Y_j - 9, u_j Y_j - 14)          [union term: vvu note s4]
#   (E) empty if k_lo_j >= k_max.
#   (C1_j) at T: (S) m0 <= Y_j - 4, A <= 2; (P5) (mode half); max over x in [0, 1/T], k in {k_lo_j, k_max} of
#       f_t = k P0 + P1 x + P2 x^2/k  (+ V-term) < 1, t in {tau, m0}; tau: + rho_j Y_j x^2/k;
#       m0: one of  cap  c_V (1 + 9/k) x^2 (c_V = 3/2),  piece  rho_j Y_{j+1} x^2/k,  ucap  (rho_j/u_j)(1 + 14/k) x^2.
#   (C2_j) at (T, lam): C2J on [Y_j, top], top = min(Y_{j+1}, (k_max+9)/(1-rho_j/2), (k_max+14)/u_j, T k_max + 4),
#       2 equal sub-pieces, conditions (i)-(iv) of band070 s3.3.
# usage: d4pu_ref.py MODE(half|s38) USEU(0|1) cmd ...
#   sweep c lo hi              every n: PASS (certified) / FAIL (no certified point found); prints last failure
#   failcert c n [piece]       certify that some non-empty piece fails at every grid point (T, lam)
#   pieces c n                 per-piece report
import sys, os, math, time
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from ivl import Iv, iv_q, isqrt_iv, cbrt_q, imin, imax

RES = '/path/to/erdos-708/results/hall_dec3'
OWN = RES + '/referee_vvu_fresh/u4_own_d200_s75.txt'        # own table (identical to the builder's tables)
RHO = {}; UT = {}
for line in open(OWN):
    if line.startswith('#'): continue
    f = line.split(); RHO[F(f[0])] = F(f[1]); UT[F(f[0])] = F(f[2])
SMAX = max(RHO)
Q = 4; DL = F(8, 35); UU = 16; EE = 15; C4 = F(6, 7); CV = F(3, 2); KAP = 9; KAPU = 14
H = F(1, 200)
TG = [F(i, 100) for i in range(150, 451)]; LAMS = [F(i, 8) for i in range(9)]

def lam_consts(lam):
    dl = lam + (1 - lam) * DL; rl = lam / dl
    E = lam * (1 + Q) + (1 - lam) * (EE + 1); U = lam + (1 - lam) * UU; b = E - U / 2
    return dl, rl, E, U, b

class Row:
    def __init__(self, c, n, mode, useu=True):
        self.c, self.n, self.mode, self.useu = F(c), n, mode, useu
        self.kex = 3 if mode == 'half' else 1
        if mode == 's38': assert self.c >= F(24, 49)
        M = self.c * n * n; self.M = M; kmax = n + self.kex; self.kmax = F(kmax)
        self.tau = M / (2 * n); self.yo = M / (2 * n - 1)
        self.m0 = cbrt_q(M); self.sM = isqrt_iv(iv_q(M))
        sig = isqrt_iv(iv_q(M / kmax)); X = 1 / self.m0
        self.A = 1 + imin(1 / sig, X / (1 - X))
        self.klo0 = max(F(71, 20) * self.yo - 14, self.yo)
        self.cap = F(7, 4) * (kmax + KAP)
        # float copies for the search
        self.Af = (self.A.lo + self.A.hi) / 2; self.m0f = (self.m0.lo + self.m0.hi) / 2
        self.sMf = math.sqrt(float(M)); self.Mf = float(M); self.tauf = float(self.tau)
        self.pcs = []; j = 0
        while True:
            sa = 4 + j * H; sb = sa + H; Ya = sa * self.yo
            if Ya >= self.cap: break
            rho = RHO[sb] if sb <= SMAX else C4
            u = UT[sb] if (useu and sb <= SMAX) else None
            klo = max(self.klo0, (1 - rho / 2) * Ya - KAP)
            if u is not None: klo = max(klo, u * Ya - KAPU)
            p = dict(j=j, sa=sa, sb=sb, Ya=Ya, Yb=sb * self.yo, rho=rho, u=u, klo=klo, empty=(klo >= self.kmax))
            if mode == 'half':
                p['p5'] = 2 * n * rho <= Ya * (2 - F(2 * n - 1, 2 * n * Q))
            else: p['p5'] = True
            self.pcs.append(p); j += 1

    # ---------------------------------------------------------------- Case 1
    def _coef(self, p, br, k, opt, flt):
        A = self.Af if flt else self.A
        ell = p['Ya']; d = ell - Q
        if flt: ell, d = float(ell), float(d)
        if br == 'tau':
            t = self.tauf if flt else self.tau; tM = (1 / (2 * self.n)) if flt else F(1, 2 * self.n)
        else:
            t = self.m0f if flt else self.m0; tM = (self.m0f / self.Mf) if flt else self.m0 / iv_q(self.M)
        A2 = A * A; t2 = t * t
        P0 = A2 / t2 + A2 * tM
        P1 = 1 - 2 * d * A2 / t2 + (2 * Q - 1) * A / t + A * tM * (2 * ell - t - 2 * d * A)
        P2 = A2 * d * d / t2 - (2 * Q - 1) * A * d / t + Q * (Q - 1) + A * d * tM * (A * d - 2 * ell + t)
        kk = float(k) if flt else k
        a0 = kk * P0; a1 = P1; a2 = P2 / kk
        rho = float(p['rho']) if flt else p['rho']
        if br == 'tau': a2 = a2 + rho * (float(p['Ya']) if flt else p['Ya']) / kk
        else:
            if opt == 'cap': a2 = a2 + (float(CV) if flt else CV) * (1 + KAP / kk)
            elif opt == 'piece': a2 = a2 + rho * (float(p['Yb']) if flt else p['Yb']) / kk
            else:
                u = float(p['u']) if flt else p['u']
                a2 = a2 + rho / u * (1 + KAPU / kk)
        return a0, a1, a2

    def _opts(self, p): return ('cap', 'piece', 'ucap') if p['u'] is not None else ('cap', 'piece')

    def c1_float(self, p, T):
        X = 1 / float(T)
        def qm(a0, a1, a2):
            v = max(a0, a0 + a1 * X + a2 * X * X)
            if a2 < 0 and 0 < -a1 / (2 * a2) < X: v = max(v, a0 - a1 * a1 / (4 * a2))
            return v
        if not p['p5'] or not (self.m0f <= float(p['Ya']) - Q and self.Af <= 2): return False
        for k in (p['klo'], self.kmax):
            if qm(*self._coef(p, 'tau', k, None, True)) >= 1 - 1e-12: return False
        for opt in self._opts(p):
            if all(qm(*self._coef(p, 'm0', k, opt, True)) < 1 - 1e-12 for k in (p['klo'], self.kmax)): return True
        return False

    @staticmethod
    def _qmax_up(a0, a1, a2, X):
        """rigorous upper bound of max_{x in [0, X]} a0 + a1 x + a2 x^2 (interval coefficients, x >= 0)."""
        A0, A1, A2 = Iv(a0.hi), Iv(a1.hi), Iv(a2.hi)
        fX = A0 + A1 * X + A2 * X * X
        if A2.hi >= 0: return max(A0.hi, fX.hi)
        if A1.hi <= 0: return A0.hi
        if (A1 + 2 * A2 * X).lo >= 0: return max(A0.hi, fX.hi)
        return (A0 - A1 * A1 / (4 * A2)).hi

    def c1_cert(self, p, T):
        if not p['p5']: return False
        if not (self.m0.hi <= p['Ya'] - Q and self.A.hi <= 2): return False
        X = iv_q(1 / F(T))
        for k in (p['klo'], self.kmax):
            if self._qmax_up(*self._coef(p, 'tau', k, None, False), X) >= 1: return False
        for opt in self._opts(p):
            if all(self._qmax_up(*self._coef(p, 'm0', k, opt, False), X) < 1 for k in (p['klo'], self.kmax)): return True
        return False

    def c1_failcert(self, p, T):
        """True if Case 1 certainly fails at T: (S) or (P5) certainly false, or for the tau-branch / for every option of
        the m0-branch some (x, k) with f >= 1 certified (lower coefficients, x a point of [0, 1/T])."""
        if not p['p5']: return True
        if self.m0.lo > p['Ya'] - Q or self.A.lo > 2: return True
        Xl = iv_q(1 / F(T)).lo
        def viol(a0, a1, a2):
            xs = [Xl]; g2, g1 = (a2.lo + a2.hi) / 2, (a1.lo + a1.hi) / 2
            if g2 < 0 and 0 < -g1 / (2 * g2) < Xl: xs.append(-g1 / (2 * g2))
            for x in xs:
                xv = Iv(x)
                if (Iv(a0.lo) + Iv(a1.lo) * xv + Iv(a2.lo) * xv * xv).lo >= 1: return True
            return False
        for k in (p['klo'], self.kmax):
            if viol(*self._coef(p, 'tau', k, None, False)): return True
        return all(any(viol(*self._coef(p, 'm0', k, opt, False)) for k in (p['klo'], self.kmax)) for opt in self._opts(p))

    # ---------------------------------------------------------------- Case 2
    def top(self, p, T):
        t = min(p['Yb'], (self.kmax + KAP) / (1 - p['rho'] / 2), F(T) * self.kmax + Q)
        if p['u'] is not None: t = min(t, (self.kmax + KAPU) / p['u'])
        return t

    def c2_float(self, p, T, lam):
        dl, rl, E, U, b = (float(x) for x in lam_consts(F(lam)))
        T = float(T); top = float(self.top(p, F(T))); ell = float(p['Ya'])
        if top <= ell: return True
        A, M, sM, tau, m0, km = self.Af, self.Mf, self.sMf, self.tauf, self.m0f, float(self.kmax)
        Yb_ = lambda y: A * (T * km + Q - y); Zb_ = lambda y: Yb_(y) + 2 * rl * y
        Ps = lambda Z: Z * Z / 4 if Z <= 2 * tau else tau * (Z - tau)
        G = lambda u, Y, Z: dl * (sM * u - Z * u ** 3 / (2 * sM) + u ** 5 / (2 * sM)) - U / 2 * Y - b * u * u
        for i in range(2):
            ya = ell + (top - ell) * i / 2; yb = ell + (top - ell) * (i + 1) / 2; Ya = Yb_(ya)
            if Ya <= m0: continue
            if Ps(max(Zb_(ya), Zb_(yb))) / (2 * M) >= 1 - 1e-12: return False
            yh = min(tau, Ya)
            if dl * math.sqrt(M / yh) * (1 - rl * yh * yb / M) < E * (1 + 1e-12): return False
            uh2 = min(tau, Ya / 2)
            if uh2 >= m0:
                ul, uh = math.sqrt(m0), math.sqrt(uh2)
                for y in (ya, yb):
                    Y, Z = Yb_(y), Zb_(y)
                    for i_ in range(61):
                        u = ul + (uh - ul) * i_ / 60
                        if G(u, Y, Z) < 1e-9 * sM * u: return False
            if Ya / 2 >= tau:
                for y in (ya, yb):
                    if dl * (1 - Ps(Zb_(y)) / (2 * M)) * sM * math.sqrt(tau) - U / 2 * Yb_(y) - b * tau < 0: return False
        return True

    def _Psi_up(self, Z):
        z = Iv(max(Z.hi, 0.0)); tau = self.tau
        if (z - 2 * tau).hi <= 0: return (z * z / 4).hi
        if (z - 2 * tau).lo >= 0: return (tau * (z - tau)).hi
        return (z * z / 4).hi
    def _Psi_lo(self, Z):
        z = Iv(max(Z.lo, 0.0)); tau = self.tau
        if (z - 2 * tau).hi <= 0: return (z * z / 4).lo
        return max(0.0, (tau * (z - tau)).lo)

    def _G_nonneg(self, ul, uh, Y, Z, dl, U, b):
        """rigorous: G(u) = dl (sqrt(M) u - Z u^3/(2 sqrt M) + u^5/(2 sqrt M)) - (U/2) Y - b u^2 >= 0 on [ul, uh]."""
        sM = self.sM
        c1 = (dl * sM).lo; c3 = (dl * Z / (2 * sM)).hi; c5 = (dl / (2 * sM)).lo
        c0 = (U * Y / 2).hi; c2 = iv_q(b).hi
        st = [(ul, uh)]; it = 0
        while st:
            a, z = st.pop(); it += 1
            if it > 20000: return False
            A, Z_ = Iv(a), Iv(z)
            lb = Iv(c1) * A - Iv(c3) * Z_ * Z_ * Z_ + Iv(c5) * A * A * A * A * A - Iv(c0) - Iv(c2) * Z_ * Z_
            if lb.lo >= 0: continue
            if z - a < 1e-12 * max(1.0, z): return False
            m = (a + z) / 2
            # quick refutation at the midpoint (upper bound < 0 means G < 0 there: no certificate possible)
            Mi = Iv(m); up = Iv((dl * sM).hi) * Mi - Iv((dl * Z / (2 * sM)).lo) * Mi * Mi * Mi + Iv((dl / (2 * sM)).hi) * Mi * Mi * Mi * Mi * Mi \
                 - Iv((U * Y / 2).lo) - Iv(iv_q(b).lo) * Mi * Mi
            if up.hi < 0: return False
            st.append((m, z)); st.append((a, m))
        return True

    def _G_up_at(self, u, Y, Z, dl, U, b):
        sM = self.sM; Mi = Iv(u)
        up = Iv((dl * sM).hi) * Mi - Iv((dl * Z / (2 * sM)).lo) * Mi * Mi * Mi + Iv((dl / (2 * sM)).hi) * Mi * Mi * Mi * Mi * Mi \
             - Iv((U * Y / 2).lo) - Iv(iv_q(b).lo) * Mi * Mi
        return up.hi

    def c2_cert(self, p, T, lam):
        T = F(T); lam = F(lam); dl, rl, E, U, b = lam_consts(lam)
        top = self.top(p, T); ell = p['Ya']
        if top <= ell: return True
        A, M, tau, m0, sM = self.A, self.M, self.tau, self.m0, self.sM
        base = T * self.kmax + Q
        Ybar = lambda y: A * (base - y); Zbar = lambda y: Ybar(y) + 2 * rl * y
        Mi = iv_q(M)
        for i in range(2):
            ya = ell + (top - ell) * i / 2; yb = ell + (top - ell) * (i + 1) / 2
            Ya = Ybar(ya)
            if Ya.hi <= m0.lo: continue
            Zm = imax(Zbar(ya), Zbar(yb))
            if self._Psi_up(Zm) / (2 * float(M)) * (1 + 1e-15) >= 1: return False
            if (iv_q(F(1)) * self._Psi_up(Zm) / (2 * Mi)).hi >= 1: return False
            yh = imin(iv_q(tau), Ya)
            v = dl * isqrt_iv(Mi / yh) * (1 - rl * yh * yb / Mi)
            if v.lo < E: return False
            uh2 = imin(iv_q(tau), Ya / 2)
            if uh2.hi >= m0.lo:
                ul = isqrt_iv(m0).lo; uh = isqrt_iv(uh2).hi
                for y in (ya, yb):
                    if not self._G_nonneg(ul, uh, Ybar(y), Zbar(y), dl, U, b): return False
            if (Ya / 2).hi >= float(tau) * (1 - 1e-15) or (Ya / 2 - tau).hi >= 0:
                for y in (ya, yb):
                    Z = Zbar(y); ps = self._Psi_up(Z)
                    g = dl * (1 - Iv(ps) / (2 * Mi)) * sM * isqrt_iv(iv_q(tau)) - U * Ybar(y) / 2 - b * iv_q(tau)
                    if g.lo < 0: return False
        return True

    def c2_failcert(self, p, T, lam):
        """True if C2J certainly fails at (T, lam)."""
        T = F(T); lam = F(lam); dl, rl, E, U, b = lam_consts(lam)
        top = self.top(p, T); ell = p['Ya']
        if top <= ell: return False
        A, M, tau, m0, sM = self.A, self.M, self.tau, self.m0, self.sM
        base = T * self.kmax + Q
        Ybar = lambda y: A * (base - y); Zbar = lambda y: Ybar(y) + 2 * rl * y
        Mi = iv_q(M)
        for i in range(2):
            ya = ell + (top - ell) * i / 2; yb = ell + (top - ell) * (i + 1) / 2
            Ya = Ybar(ya)
            if not (Ya.lo > m0.hi): continue                      # applicability not certain: skip this sub-piece
            Zm = imax(Zbar(ya), Zbar(yb))
            if (Iv(self._Psi_lo(Zm)) / (2 * Mi)).lo >= 1: return True
            yh = imin(iv_q(tau), Ya)
            v = dl * isqrt_iv(Mi / yh) * (1 - rl * yh * yb / Mi)
            if v.hi < E: return True
            uh2 = imin(iv_q(tau), Ya / 2)
            if uh2.lo >= m0.hi:
                ul = isqrt_iv(m0).hi; uh = isqrt_iv(uh2).lo
                for y in (ya, yb):
                    Y, Z = Ybar(y), Zbar(y)
                    for k_ in range(401):
                        u = ul + (uh - ul) * k_ / 400
                        if ul <= u <= uh and self._G_up_at(u, Y, Z, dl, U, b) < 0: return True
            if (Ya / 2 - tau).lo >= 0:
                for y in (ya, yb):
                    Z = Zbar(y); ps = self._Psi_lo(Z)
                    g = dl * (1 - Iv(ps) / (2 * Mi)) * sM * isqrt_iv(iv_q(tau)) - U * Ybar(y) / 2 - b * iv_q(tau)
                    if g.hi < 0: return True
        return False

    # ---------------------------------------------------------------- search
    def piece_search(self, p, maxtries=40):
        """float search, then interval certificate; returns (T, lam) or None."""
        lo, hi = 0, len(TG) - 1
        if not self.c1_float(p, TG[hi]): i1 = None
        else:
            while lo < hi:
                mid = (lo + hi) // 2
                if self.c1_float(p, TG[mid]): hi = mid
                else: lo = mid + 1
            i1 = lo
        cands = []
        if i1 is not None:
            for i in range(i1, min(len(TG), i1 + maxtries)):
                for lam in reversed(LAMS):
                    if self.c2_float(p, TG[i], lam): cands.append((TG[i], lam)); break
                if len(cands) >= 3: break
        for T, lam in cands:
            if self.c1_cert(p, T) and self.c2_cert(p, T, lam): return (T, lam)
        # fallback: rigorous scan near i1 (float prefilter may be slightly off)
        if i1 is not None:
            for i in range(max(0, i1 - 2), min(len(TG), i1 + 6)):
                if not self.c1_cert(p, TG[i]): continue
                for lam in reversed(LAMS):
                    if self.c2_cert(p, TG[i], lam): return (TG[i], lam)
        return None

    def check(self, stop=True):
        res = []; ok = True
        for p in self.pcs:
            if p['empty']: res.append((p['j'], 'E')); continue
            g = self.piece_search(p)
            res.append((p['j'], g))
            if g is None:
                ok = False
                if stop: break
        return ok, res

    def failcert_piece(self, p):
        """every grid point (T, lam) certified failing on piece p?"""
        if p['empty']: return False
        for T in TG:
            if self.c1_failcert(p, T): continue
            if all(self.c2_failcert(p, T, lam) for lam in LAMS): continue
            return False
        return True

if __name__ == '__main__':
    mode, useu, cmd = sys.argv[1], sys.argv[2] == '1', sys.argv[3]; t0 = time.time()
    tag = 'D4P%s(ref, %s, k<=n+%d, H=1/200)' % ('-VVu' if useu else '', mode, 3 if mode == 'half' else 1)
    if cmd == 'sweep':
        c = F(sys.argv[4]); lo, hi = int(sys.argv[5]), int(sys.argv[6]); fails = []
        for n in range(lo, hi + 1):
            ok, res = Row(c, n, mode, useu).check()
            if not ok: fails.append((n, res[-1][0]))
        last = max((f[0] for f in fails), default=None)
        print('%s c=%s every n in [%d, %d]: %d n not certified; last = %s; failing (n, piece): %s; %.0f s'
              % (tag, c, lo, hi, len(fails), last, fails[-12:], time.time() - t0), flush=True)
    elif cmd == 'list':
        c = F(sys.argv[4]); ns = [int(x) for x in sys.argv[5].split(',')]; bad = []
        for n in ns:
            ok, res = Row(c, n, mode, useu).check()
            if not ok: bad.append((n, res[-1][0]))
        print('%s c=%s n in %s: not certified %s; %.0f s' % (tag, c, ns if len(ns) < 30 else '%d values %d..%d' % (len(ns), min(ns), max(ns)), bad if bad else 'none', time.time() - t0), flush=True)
    elif cmd == 'failcert':
        c = F(sys.argv[4]); n = int(sys.argv[5]); row = Row(c, n, mode, useu)
        want = [int(sys.argv[6])] if len(sys.argv) > 6 else None
        ok, res = row.check(stop=False)
        bad = [j for j, g in res if g is None]
        cert = []
        for p in row.pcs:
            if p['j'] in (want or bad):
                if row.failcert_piece(p): cert.append(p['j'])
                if cert and want is None: break
        print('%s c=%s n=%d: search finds no point on pieces %s; certified failing at every grid point (T 1.50..4.50, lam i/8): %s; %.0f s'
              % (tag, c, n, bad, cert if cert else 'NONE', time.time() - t0), flush=True)
    elif cmd == 'pieces':
        c = F(sys.argv[4]); n = int(sys.argv[5]); row = Row(c, n, mode, useu); ok, res = row.check(stop=False)
        print('%s c=%s n=%d: %s' % (tag, c, n, 'PASS' if ok else 'FAIL'))
        for (j, g), p in zip(res, row.pcs):
            print('  piece %d s=[%s,%s] rho=%s u=%s klo=%.3f kmax=%s top(T=g)=%s: %s' % (j, float(p['sa']), float(p['sb']), p['rho'], p['u'],
                  float(p['klo']), p['kmax'] if 'kmax' in p else row.kmax, '' if not isinstance(g, tuple) else float(row.top(p, g[0])), g))
