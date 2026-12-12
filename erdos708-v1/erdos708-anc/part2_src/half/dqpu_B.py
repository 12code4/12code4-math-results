# half, VVu builder 2026-12-05: checker B for row D4P with the Lemma VVu union count (notes/vvu-claude-2026-12-05.md,
# section 5).  A COPY of half/dqp_B.py (unchanged); shares no code with dqpu_A.py / dqp_A.py (only the tables are read).
# Changes, written from the note: count k > max((1 - rho_j/2) y_V - 9, u_j y_V - 14) (u_j = u4(s_{j+1}), Lemma VVu table,
# no union term above the table) in the piece's k_lo (emptiness and the Case-1 k-range) and in the Case-2 top
# (k_max + 14)/u_j; Case 1 m0-branch gets the third V-V option rho_j (k + 14)/u_j.  H, rho and u tables set by the driver.
# half: checker B for rows DqP (q = 2, 3, 4; k <= n + KEX, KEX = 3) at c <= 1/2.  Generalises d4low/d4p_B.py (S38,
# itself written from the note, not from checker A) to q = 2, 3, 4; shares no code with half/dqp_A.py (only the VVs
# tables are read).  The assert c >= 24/49 (global step-5/8 shortcut) is replaced by the per-piece condition (P5) of
# notes/half-claude-2026-12-04.md, section 3, checked in exact rational arithmetic:
#   (P5)  rho_j * 2n <= Y_j (2 - (2n-1)/(2nq)),   Y_j = s_j c n^2/(2n-1);  a piece failing (P5) is not certified.  mpmath interval arithmetic (iv, 30 digits, directed
# rounding) at single n with M0 = c n^2 exact.  Case 1 in the UNEXPANDED form k Phi_t(x/k) with bisection in x;
# Case 2 every sub-condition with naive interval bisection in u (no mean-value form, no concavity).  B searches its own
# grid point (T, lam) per piece (T ascending from 1.50 in steps 1/100, lam = 1, 7/8, ..., 0).
# usage: dqp_B.py q pass c n | q fail c n | q sample c lo hi count seed
import sys, time, random
from fractions import Fraction as F
from mpmath import iv
iv.dps = 30
RES = '/path/to/erdos-708/results/hall_dec3'
# q: (delta_min, u_q, e_q, VV* constant c_q, KAP = q(q+1)/2 - 1, window k > K1 y_o - K0, VVs table)
PARS = {2: (F(1, 3), 4, 3, F(2, 5), 2, F(2), 2, RES + '/half/vvs_q2.txt'),
        3: (F(4, 15), 8, 7, F(20, 31), 5, F(8, 3), 6, RES + '/half/vvs_q3.txt'),
        4: (F(8, 35), 16, 15, F(6, 7), 9, F(71, 20), 14, RES + '/d4low/vvs_q4.txt')}
Q = int(sys.argv[1]) if __name__ == '__main__' else 4
KEX = 3
DM, UQ, EQ, CQ, KAP, K1, K0, TAB = PARS[Q]
YCAP = 1 / (1 - CQ / 2); CV = CQ * YCAP
H = F(1, 20); SUB = 2
TG = [F(i, 100) for i in range(150, 451)]; LAMS = [F(i, 8) for i in range(8, -1, -1)]
RH = {}
for ln in open(TAB):
    if ln[0] != '#': a, b = ln.split()[:2]; RH[F(a)] = F(b)
SMAX = max(RH)
def rho(s): return RH[s] if s <= SMAX else CQ
KAPU = 14; UB = {}
def uu(s): return UB.get(s)
def q(x): return iv.mpf(x.numerator) / x.denominator if isinstance(x, F) else iv.mpf(x)
def lo(x): return x.a
def hi(x): return x.b
def mn(a, b): return iv.mpf([min(lo(a), lo(b)), min(hi(a), hi(b))])
def mx(a, b): return iv.mpf([max(lo(a), lo(b)), max(hi(a), hi(b))])
def cb(x): return iv.exp(iv.log(x) / 3)

class Row:
    def __init__(s, c, n):
        s.c, s.n = c, n; s.M = q(c * n * n); s.kmax = iv.mpf(n + KEX)
        X = 1 / cb(s.M); s.A = 1 + mn(1 / iv.sqrt(s.M / s.kmax), X / (1 - X))
        s.tau = s.M / (2 * n); s.yo = s.M / (2 * n - 1); s.m0 = cb(s.M); s.sM = iv.sqrt(s.M)
        s.klo = mx(q(K1) * s.yo - K0, s.yo); s.cap = q(YCAP) * (s.kmax + KAP)
        s.pcs = []; j = 0
        while True:
            sa = Q + j * H; Ya = q(sa) * s.yo
            if lo(Ya) >= hi(s.cap): break
            r = rho(sa + H); u = uu(sa + H); klo_j = mx(s.klo, (1 - q(r) / 2) * Ya - KAP)
            if u is not None: klo_j = mx(klo_j, q(u) * Ya - KAPU)
            Yex = sa * c * n * n / (2 * n - 1)
            p5 = r * 2 * n <= Yex * (2 - F(2 * n - 1, 2 * n * Q))
            s.pcs.append(dict(j=j, rho=r, u=u, p5=p5, Ya=Ya, Yb=q(sa + H) * s.yo, klo=klo_j, empty=lo(klo_j) >= hi(s.kmax)))
            j += 1

    def Phi(s, t, xi, k, pc, opt):
        A, M, ell = s.A, s.M, pc['Ya']; d = ell - Q; w = 1 - d * xi
        v = xi + A * A * w * w / (t * t) + (2 * Q - 1) * A * w * xi / t + Q * (Q - 1) * xi * xi + A * w * t * (A * w + (2 * ell - t) * xi) / M
        if t is s.tau: v += q(pc['rho']) * ell * xi * xi
        elif opt == 0: v += q(CV) * (k + KAP) * xi * xi
        elif opt == 2 and pc['u'] is not None: v += q(pc['rho']) * (k + KAPU) / q(pc['u']) * xi * xi
        else: v += q(pc['rho']) * pc['Yb'] * xi * xi
        return v
    def case1(s, pc, T, cert=False):
        if not pc['p5']: return cert
        d = pc['Ya'] - Q
        side = hi(s.m0) <= lo(d) and hi(s.A) <= 2
        if not cert and not side: return False
        if cert and not (lo(s.m0) <= hi(d) and lo(s.A) <= 2): return True
        X = 1 / q(T); res = []
        for opt in (0, 1, 2):
            good = True; viol = False
            for t in (s.tau, s.m0):
                for k in (pc['klo'], s.kmax):
                    f = lambda x: k * s.Phi(t, x / k, k, pc, opt)
                    if cert:
                        for i in range(1, 65):
                            if lo(f(iv.mpf(lo(X)) * i / 64)) >= 1: viol = True
                        continue
                    st = [(iv.mpf(0), iv.mpf(hi(X)))]; cnt = 0
                    while st and good:
                        a, b = st.pop(); cnt += 1
                        if cnt > 20000: good = False; break
                        if hi(f(iv.mpf([lo(a), hi(b)]))) < 1: continue
                        m = iv.mpf(lo((a + b) / 2))
                        if lo(f(m)) >= 1: good = False; break
                        st += [(a, m), (m, b)]
            res.append(viol if cert else good)
        return all(res) if cert else any(res)

    def case2(s, pc, T, lam, cert=False):
        M, tau, m0, A, kmax, sM = s.M, s.tau, s.m0, s.A, s.kmax, s.sM
        lam = q(lam); dl = lam + (1 - lam) * q(DM); rl = lam / dl
        E = (Q + 1) * lam + (EQ + 1) * (1 - lam); U = lam + UQ * (1 - lam); b = E - U / 2
        T = q(T); Ya0 = pc['Ya']
        top = mn(mn(pc['Yb'], (kmax + KAP) / (1 - q(pc['rho']) / 2)), T * kmax + Q)
        if pc['u'] is not None: top = mn(top, (kmax + KAPU) / q(pc['u']))
        if hi(top) <= lo(Ya0): return not cert
        if lo(top) < hi(Ya0): return False
        Ybar = lambda y: A * (T * kmax + Q - y)
        Zbar = lambda y: Ybar(y) + 2 * rl * y
        Psi = lambda Z: Z * Z / 4 - iv.mpf([max(0, lo(Z / 2 - tau)), max(0, hi(Z / 2 - tau))]) ** 2
        G = lambda u, Y, Z: dl * (sM * u - Z * u ** 3 / (2 * sM) + u ** 5 / (2 * sM)) - U / 2 * Y - b * u * u
        for i in range(SUB):
            ya = Ya0 + (top - Ya0) * i / SUB; yb = Ya0 + (top - Ya0) * (i + 1) / SUB; Yv = Ybar(ya)
            if not cert and hi(Yv) <= lo(m0): continue
            if cert and hi(Yv) <= hi(m0): continue
            th = Psi(mx(Zbar(ya), Zbar(yb))) / (2 * M)
            if cert and lo(th) >= 1: return True
            if not cert and not hi(th) < 1: return False
            yh = mn(tau, Yv); v1 = dl * iv.sqrt(M / yh) * (1 - rl * yh * yb / M)
            if cert and hi(v1) < lo(E): return True
            if not cert and not lo(v1) >= hi(E): return False
            uh2 = mn(tau, Yv / 2)
            if (not cert and hi(uh2) >= lo(m0)) or (cert and lo(uh2) > hi(m0)):
                ua = iv.mpf(lo(iv.sqrt(m0))); ub = iv.mpf(hi(iv.sqrt(uh2)) if not cert else lo(iv.sqrt(uh2)))
                for y in (ya, yb):
                    Y, Z = Ybar(y), Zbar(y)
                    if cert:
                        for k_ in range(1, 200):
                            u = iv.mpf(lo(iv.mpf(hi(iv.sqrt(m0))) + (ub - iv.mpf(hi(iv.sqrt(m0)))) * k_ / 200))
                            if hi(G(u, Y, Z)) < 0: return True
                        continue
                    st = [(ua, ub)]; cnt = 0
                    while st:
                        a, bb = st.pop(); cnt += 1
                        if cnt > 200000: return False
                        if lo(G(iv.mpf([lo(a), hi(bb)]), Y, Z)) >= 0: continue
                        m = iv.mpf(lo((a + bb) / 2))
                        if hi(G(m, Y, Z)) < 0: return False
                        st += [(a, m), (m, bb)]
            vneed = (hi(Yv / 2) >= lo(tau)) if not cert else (lo(Yv / 2) >= hi(tau))
            if vneed:
                for y in (ya, yb):
                    gt = dl * (1 - Psi(Zbar(y)) / (2 * M)) * sM * iv.sqrt(tau) - U / 2 * Ybar(y) - b * tau
                    if cert and hi(gt) < 0: return True
                    if not cert and not lo(gt) >= 0: return False
        return not cert

    def piece_pass(s, pc, extra=6):
        for i, T in enumerate(TG):
            if not s.case1(pc, T): continue
            for T2 in TG[i:i + extra]:
                for lam in LAMS:
                    if s.case2(pc, T2, lam): return (T2, lam)
            return None
        return None
    def passes(s):
        used = []
        for pc in s.pcs:
            if pc['empty']: used.append('e'); continue
            g = s.piece_pass(pc)
            if g is None: return False, pc['j']
            used.append(g)
        return True, used
    def fails(s):
        for pc in s.pcs:
            if pc['empty']: continue
            allf = True
            for T in TG:
                if s.case1(pc, T, cert=True): continue
                if all(s.case2(pc, T, lam, cert=True) for lam in LAMS): continue
                allf = False; break
            if allf: return pc['j']
        return None

if __name__ == '__main__':
    sys.argv = sys.argv[1:]; mode = sys.argv[1]; c = F(sys.argv[2]); t0 = time.time()
    if mode == 'pass':
        n = int(sys.argv[3]); ok, info = Row(c, n).passes()
        print('D%dP checker B' % Q + '  c=%s n=%d: %s; %.1f s' % (c, n, ('certified PASS, %d pieces (%d empty)' % (len(info), info.count('e'))) if ok
              else 'not certified (piece %s)' % info, time.time() - t0), flush=True)
    elif mode == 'fail':
        n = int(sys.argv[3]); j = Row(c, n).fails()
        print('D%dP checker B' % Q + '  c=%s n=%d: %s; %.1f s' % (c, n, ('piece %d: every grid point certified FAILING' % j) if j is not None
              else 'no piece certified failing', time.time() - t0), flush=True)
    elif mode == 'sample':
        lo_, hi_, cnt, seed = int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
        rnd = random.Random(seed); ns = sorted(set([lo_, hi_] + [rnd.randint(lo_, hi_) for _ in range(cnt)]))
        bad = [n for n in ns if not Row(c, n).passes()[0]]
        print('D%dP checker B' % Q + '  c=%s: %d values of n in [%d, %d] (uniform, seed %d): not certified %s; %.0f s'
              % (c, len(ns), lo_, hi_, seed, bad or 'none', time.time() - t0), flush=True)
