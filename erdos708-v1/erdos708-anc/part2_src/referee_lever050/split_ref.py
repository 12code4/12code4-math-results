# Referee of Entry 284 (Claude, 2026-12-05), item 4: OWN implementation of row D4P-VVu-S (the split by R(V)).
# Written from notes/lever050 s1-s2, band070 s3.3 (C2J) and d4low s3 (D4P); lever050/dqps_A.py and dqps_B.py were read
# to understand the builder's choices but no line of them is imported or copied.
#
# Unsplit parts: the Entry 281 referee's independent program referee_vvu_fresh/d4pu_ref.py (Row: pieces, rho_j, u_j,
# k_lo, emptiness, (P5), Case 1 c1_cert / c1_float / c1_failcert), imported read-only.
# Own code here:
#   * Part A (R <= r): a new piece dict with rho -> min(rho_j, r) and k_lo, emptiness, (P5) RECOMPUTED here from r in
#     exact Fractions; Case 1 then by d4pu_ref.c1_cert on that dict (its tau-branch V-V term and its m0 options
#     'piece', 'ucap' read p['rho']; the 'cap' option uses c_V = 3/2 and does not depend on rho).
#   * Case 2 (C2J of band070 s3.3 with D4P's constants), own code, for both parts, with
#       rho_lam = lam / delta_lam * om,  E = lam (1 + q + xe) + (1 - lam)(e + 1)
#     (om = 1, xe = 0 unsplit and Part A; om = 1 - r/4, xe = 3 in Part B, Lemma OV), the Case-2 y-range
#     [Y_j, top], top = min(Y_{j+1}, (k_max + 9)/(1 - rho/2), (k_max + 14)/u_j, T k_max + 4) (rho = piece rho; r in A),
#     cut into SUB equal sub-pieces; conditions (i)-(iv); rigorous with outward-rounded doubles (referee_vvu_fresh/ivl.py)
#     around exact Fractions.  Three modes: float (search), cert (certified pass), fail (certified failure).
#   * the split search and the failure certificate.
import sys, os, math, time
from fractions import Fraction as F
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'referee_vvu_fresh'))
sys.dont_write_bytecode = True
import d4pu_ref as R0
from ivl import Iv, iv_q, isqrt_iv, imin, imax

Q = 4; DL = F(8, 35); UU = 16; EE = 15; KAP = 9; KAPU = 14; OVX = 3
TG = [F(i, 100) for i in range(150, 451)]; LAMS = [F(i, 8) for i in range(9)]; RD = 200
SUB = 2

def consts(lam, om, xe):
    dl = lam + (1 - lam) * DL; rl = lam / dl * om
    E = lam * (1 + Q + xe) + (1 - lam) * (EE + 1); U = lam + (1 - lam) * UU; b = E - U / 2
    return dl, rl, E, U, b

class SRow(R0.Row):
    """d4pu_ref.Row plus Part A pieces, own Case 2 and the split."""
    def partA(self, p, r):
        rr = min(p['rho'], r); Ya = p['Ya']
        klo = max(self.klo0, (1 - rr / 2) * Ya - KAP)
        if p['u'] is not None: klo = max(klo, p['u'] * Ya - KAPU)
        q = dict(p); q['rho'] = rr; q['klo'] = klo; q['empty'] = klo >= self.kmax
        q['p5'] = (2 * self.n * rr <= Ya * (2 - F(2 * self.n - 1, 2 * self.n * Q))) if self.mode == 'half' else True
        return q

    def top2(self, p, T):
        t = min(p['Yb'], (self.kmax + KAP) / (1 - p['rho'] / 2), F(T) * self.kmax + Q)
        if p['u'] is not None: t = min(t, (self.kmax + KAPU) / p['u'])
        return t

    # ---------------- Case 2, float
    def c2f(self, p, T, lam, om=F(1), xe=0):
        dl, rl, E, U, b = (float(x) for x in consts(F(lam), F(om), xe))
        top = self.top2(p, T); ell = p['Ya']
        if top <= ell: return True
        top, ell, T = float(top), float(ell), float(T)
        A, M, sM, tau, m0, km = self.Af, self.Mf, self.sMf, self.tauf, self.m0f, float(self.kmax)
        Yb_ = lambda y: A * (T * km + Q - y); Zb_ = lambda y: Yb_(y) + 2 * rl * y
        Ps = lambda Z: Z * Z / 4 if Z <= 2 * tau else tau * (Z - tau)
        for i in range(SUB):
            ya = ell + (top - ell) * i / SUB; yb = ell + (top - ell) * (i + 1) / SUB; Ya = Yb_(ya)
            if Ya <= m0: continue
            if Ps(max(Zb_(ya), Zb_(yb))) / (2 * M) >= 1 - 1e-12: return False
            yh = min(tau, Ya)
            if dl * math.sqrt(M / yh) * (1 - rl * yh * yb / M) < E + 1e-9: return False
            uh2 = min(tau, Ya / 2)
            if uh2 >= m0:
                ul, uh = math.sqrt(m0), math.sqrt(uh2)
                for y in (ya, yb):
                    Y, Z = Yb_(y), Zb_(y)
                    for k in range(81):
                        u = ul + (uh - ul) * k / 80
                        if dl * (sM * u - Z * u ** 3 / (2 * sM) + u ** 5 / (2 * sM)) - U / 2 * Y - b * u * u < 1e-9 * sM: return False
            if Ya / 2 >= tau:
                for y in (ya, yb):
                    if dl * (1 - Ps(Zb_(y)) / (2 * M)) * sM * math.sqrt(tau) - U / 2 * Yb_(y) - b * tau < 0: return False
        return True

    # ---------------- Case 2, rigorous
    def _Psi(self, Z, up):
        """Psi(Z) = max_{0<y<=tau} y(Z - y): Z^2/4 (Z <= 2 tau), tau(Z - tau) else; nondecreasing in Z >= 0.
        up=True: an upper bound valid for every Z in the interval; up=False: a lower bound."""
        tau = iv_q(self.tau)
        z = Iv(max(Z.hi if up else Z.lo, 0.0))
        a = z * z / 4; bb = tau * (z - tau)
        # Psi(z) = min(z^2/4, ... )?  For z <= 2 tau: z^2/4 <= tau(z - tau)? no: z^2/4 - tau z + tau^2 = (z/2 - tau)^2 >= 0,
        # so Psi(z) = z^2/4 - (z/2 - tau)_+^2 = min over the two closed forms is wrong; use the case split rigorously.
        d = z - 2 * tau
        if d.hi <= 0: v = a
        elif d.lo >= 0: v = bb
        else: v = Iv(min(a.lo, bb.lo), max(a.hi, bb.hi))   # z within rounding of 2 tau: both forms agree there
        return v.hi if up else max(v.lo, 0.0)

    def _Gpos(self, ul, uh, Y, Z, dl, U, b):
        """rigorous G(u) >= 0 on [ul, uh] (0 < ul): G = dl (sM u - Z u^3/(2 sM) + u^5/(2 sM)) - (U/2) Y - b u^2.
        On [a, z]: lower bound dl sM a - dl Z z^3/(2 sM) + dl a^5/(2 sM) - (U/2) Y - b z^2 (all coefficients >= 0)."""
        sM = self.sM; dlI = iv_q(dl); bI = iv_q(b)
        c1 = (dlI * sM).lo; c3 = (dlI * Z / (2 * sM)).hi; c5 = (dlI / (2 * sM)).lo
        c0 = (iv_q(U) * Y / 2).hi; c2 = bI.hi
        assert b > 0 and c3 >= 0
        stack = [(ul, uh)]; it = 0
        while stack:
            a, z = stack.pop(); it += 1
            if it > 40000: return False
            A_, Z_ = Iv(a), Iv(z)
            lb = Iv(c1) * A_ - Iv(c3) * Z_ * Z_ * Z_ + Iv(c5) * A_ * A_ * A_ * A_ * A_ - Iv(c0) - Iv(c2) * Z_ * Z_
            if lb.lo >= 0: continue
            if z - a <= 1e-11 * z: return False
            m = 0.5 * (a + z)
            if not (a < m < z): return False
            stack.append((a, m)); stack.append((m, z))
        return True

    def _G_up(self, u, Y, Z, dl, U, b):
        """rigorous upper bound of G at the point u."""
        sM = self.sM; dlI = iv_q(dl); u_ = Iv(u)
        g = dlI * (sM * u_ - Iv(Z.lo) * u_ * u_ * u_ / (2 * sM) + u_ * u_ * u_ * u_ * u_ / (2 * sM)) - iv_q(U) * Iv(Y.lo) / 2 - iv_q(b) * u_ * u_
        return g.hi

    def c2(self, p, T, lam, om=F(1), xe=0, fail=False):
        """fail=False: True iff C2J is certified to hold.  fail=True: True iff some condition is certified violated
        (a sub-piece counts only when its applicability is certain)."""
        T = F(T); lam = F(lam); om = F(om)
        dl, rl, E, U, b = consts(lam, om, xe)
        top = self.top2(p, T); ell = p['Ya']
        if top <= ell: return not fail
        A, M, tau, m0, sM = self.A, self.M, self.tau, self.m0, self.sM
        Mi = iv_q(M); tauI = iv_q(tau); base = T * self.kmax + Q
        Ybar = lambda y: A * iv_q(base - y)
        Zbar = lambda y: Ybar(y) + iv_q(2 * rl * y)
        for i in range(SUB):
            ya = ell + (top - ell) * i / SUB; yb = ell + (top - ell) * (i + 1) / SUB
            Ya = Ybar(ya)
            if not fail:
                if Ya.hi <= m0.lo: continue
            else:
                if not Ya.lo > m0.hi: continue
            Za, Zb = Zbar(ya), Zbar(yb); Zm = imax(Za, Zb)
            # (i)
            if not fail:
                if (Iv(self._Psi(Zm, True)) / (2 * Mi)).hi >= 1: return False
            else:
                if (Iv(self._Psi(Zm, False)) / (2 * Mi)).lo >= 1: return True
            # (ii)
            yh = imin(tauI, Ya)
            v = iv_q(dl) * isqrt_iv(Mi / yh) * (1 - iv_q(rl) * yh * iv_q(yb) / Mi)
            if not fail:
                if v.lo < E: return False
            else:
                if v.hi < E: return True
            # (iii)
            uh2 = imin(tauI, Ya / 2)
            if not fail:
                if uh2.hi >= m0.lo:
                    ul = isqrt_iv(m0).lo; uh = isqrt_iv(Iv(max(uh2.hi, m0.lo))).hi
                    for y in (ya, yb):
                        if not self._Gpos(ul, uh, Ybar(y), Zbar(y), dl, U, b): return False
            else:
                if uh2.lo >= m0.hi:
                    ul = isqrt_iv(m0).hi; uh = isqrt_iv(uh2).lo
                    if ul <= uh:
                        for y in (ya, yb):
                            Y, Z = Ybar(y), Zbar(y)
                            for k in range(401):
                                u = ul + (uh - ul) * k / 400
                                if ul <= u <= uh and self._G_up(u, Y, Z, dl, U, b) < 0: return True
            # (iv)
            d = Ya / 2 - tauI
            if (not fail and d.hi >= 0) or (fail and d.lo >= 0):
                st = isqrt_iv(tauI)
                for y in (ya, yb):
                    ps = self._Psi(Zbar(y), not fail)
                    g = iv_q(dl) * (1 - Iv(ps) / (2 * Mi)) * sM * st - iv_q(U) * Ybar(y) / 2 - iv_q(b) * tauI
                    if not fail and g.lo < 0: return False
                    if fail and g.hi < 0: return True
        return not fail

    # ---------------- per piece
    def find_TL(self, p, om=F(1), xe=0, ntries=40, ncand=3):
        """float search: least T with Case 1 (float), then the largest lam with Case 2; certify; return (T, lam)."""
        if not self.c1_float(p, TG[-1]): return None
        lo, hi = 0, len(TG) - 1
        while lo < hi:
            m = (lo + hi) // 2
            if self.c1_float(p, TG[m]): hi = m
            else: lo = m + 1
        cands = []
        for i in range(lo, min(len(TG), lo + ntries)):
            for lam in reversed(LAMS):
                if self.c2f(p, TG[i], lam, om, xe): cands.append((TG[i], lam)); break
            if len(cands) >= ncand: break
        for T, lam in cands:
            if self.c1_cert(p, T) and self.c2(p, T, lam, om, xe): return (T, lam)
        for i in range(max(0, lo - 2), min(len(TG), lo + 8)):          # rigorous fallback near the C1 threshold
            if not self.c1_cert(p, TG[i]): continue
            for lam in reversed(LAMS):
                if self.c2(p, TG[i], lam, om, xe): return (TG[i], lam)
        return None

    def float_ok(self, p, om=F(1), xe=0):
        if not self.c1_float(p, TG[-1]): return False
        lo, hi = 0, len(TG) - 1
        while lo < hi:
            m = (lo + hi) // 2
            if self.c1_float(p, TG[m]): hi = m
            else: lo = m + 1
        return any(self.c2f(p, TG[i], lam, om, xe) for i in range(lo, min(len(TG), lo + 40)) for lam in LAMS)

    def split_piece(self, p, ndown=12):
        """('s', r, gA, gB): Part A at r (gA = 'E' or (T, lam)) and Part B at r, both certified; None if not found."""
        rho = p['rho']; imx = int(rho * RD)
        if F(imx, RD) >= rho: imx -= 1
        if imx < 0: return None
        def Aok(i):
            q = self.partA(p, F(i, RD))
            return q['empty'] or self.float_ok(q)
        if not Aok(0): return None
        lo, hi = 0, imx
        if Aok(hi): lo = hi
        else:
            while hi - lo > 1:
                m = (lo + hi) // 2
                if Aok(m): lo = m
                else: hi = m
        for i in range(lo, max(-1, lo - ndown), -1):
            r = F(i, RD); om = 1 - r / 4
            gB = self.find_TL(p, om, OVX)
            if gB is None: continue
            q = self.partA(p, r)
            if q['empty']: return ('s', r, 'E', gB)
            gA = self.find_TL(q)
            if gA is not None: return ('s', r, gA, gB)
        return None

    def check_split(self, stop=True):
        """per piece: 'E', (T, lam) unsplit, ('s', r, gA, gB), or None."""
        out = []; ok = True; nsplit = 0
        for p in self.pcs:
            if p['empty']: out.append((p['j'], 'E')); continue
            g = self.find_TL(p)
            if g is None:
                g = self.split_piece(p)
                if g is not None: nsplit += 1
            out.append((p['j'], g))
            if g is None:
                ok = False
                if stop: break
        return ok, out, nsplit

    # ---------------- failure certificate
    def allfail(self, p, om=F(1), xe=0):
        """every grid point (T, lam) certified failing for the piece dict p (Case 1 at T, or Case 2 at every lam)."""
        for T in TG:
            if self.c1_failcert(p, T): continue
            if all(self.c2(p, T, lam, om, xe, fail=True) for lam in LAMS): continue
            return False
        return True

    def failcert_split(self, p):
        """True iff: p non-empty; unsplit fails at every grid point; and for every r = i/200 < rho_j, Part B fails at
        every grid point or Part A is non-empty and fails at every grid point."""
        if p['empty']: return False
        if not self.allfail(p): return False
        rho = p['rho']
        for i in range(0, int(rho * RD) + 1):
            r = F(i, RD)
            if r >= rho: break
            if self.allfail(p, 1 - r / 4, OVX): continue
            q = self.partA(p, r)
            if not q['empty'] and self.allfail(q): continue
            return False
        return True

if __name__ == '__main__':
    mode, cmd = sys.argv[1], sys.argv[2]; t0 = time.time()
    kex = 3 if mode == 'half' else 1
    if cmd == 'check':                      # check MODE check M n   (M0 = M, c = M/n^2)
        M, n = int(sys.argv[3]), int(sys.argv[4]); row = SRow(F(M, n * n), n, mode, True)
        ok, out, ns = row.check_split(stop=False)
        bad = [j for j, g in out if g is None]
        print('D4P-VVu-S(own split, k<=n+%d) n=%d M0=%d (c=%.5f): %s; %d pieces, %d empty, %d unsplit, %d split; failing pieces %s; %.0f s'
              % (kex, n, M, M / n / n, 'PASS' if ok else 'NOT CERTIFIED', len(out), sum(1 for _, g in out if g == 'E'),
                 sum(1 for _, g in out if isinstance(g, tuple) and g[0] != 's'), ns, bad[:20], time.time() - t0), flush=True)
    elif cmd == 'failcert':                 # failcert MODE M n j
        M, n, j = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]); row = SRow(F(M, n * n), n, mode, True)
        p = [x for x in row.pcs if x['j'] == j][0]
        res = row.failcert_split(p)
        print('D4P-VVu-S(own split, k<=n+%d) n=%d M0=%d piece %d (s in [%s, %s], rho=%s, u=%s): every grid point unsplit and '
              'every split r = i/200 < rho certified failing: %s; %.0f s'
              % (kex, n, M, j, float(p['sa']), float(p['sb']), p['rho'], p['u'], res, time.time() - t0), flush=True)
