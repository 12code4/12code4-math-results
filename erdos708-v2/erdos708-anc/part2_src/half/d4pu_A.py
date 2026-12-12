# half, VVu builder 2026-12-05: S38's checker A for row D4P (k <= n+1, c >= 24/49; used for the sub-bands [c', 0.6))
# with the Lemma VVu union count (notes/vvu-claude-2026-12-05.md, section 5).  A COPY of d4low/d4p_A.py (unchanged) with
# the same changes as half/dqpu_A.py: k_lo_j = max(.., (1 - rho_j/2) Y_j - 9, u_j Y_j - 14) (emptiness, Case-1 k-range),
# Case-2 top min(.., (k_max + 9)/(1 - rho_j/2), (k_max + 14)/u_j, ..), and a third m0-branch V-V option rho_j (k+14)/u_j.
# u_j = u4(s_{j+1}) from the Lemma VVu table (no union term above it); H, rho and u tables set by half/d4puf.py.
# d4low checker A for row D4P (note: notes/d4low-claude-2026-12-04.md, sections 3-4).
# Row D4P = S36's row D4L (m' = |V_min| = 4, k <= n+1) with the y_V-range cut into pieces
#   [Y_j, Y_{j+1}),  Y_j = s_j y_o(M0),  s_j = 4 + j/20,
# and on each piece its own split T_j (Case 1: Lambda* >= T_j k / Case 2: Lambda* < T_j k), its own lambda_j, and the
# spread-dependent V-V constant rho_j = rho_4(s_{j+1}) of Lemma VVs (table results/hall_dec3/d4low/vvs_q4.txt).
#   empty piece : (1 - rho_j/2) Y_j - 9 >= k_max          (cap: k > (1 - R/2) y_V - 9, R <= rho_j, y_V >= Y_j)
#   Case 1_j    : S30's C1Q (expanded form) with y_m -> Y_j (lower end of the piece), c_q -> rho_j in the tau-branch,
#                 m0-branch V-term either c_V (k + kappa) (VV*) or rho_j Y_{j+1} (constant), k in {k_lo_j, k_max},
#                 k_lo_j = max((71/20) y_o - 14, (1 - rho_j/2) Y_j - 9)
#   Case 2_j    : S30's C2J on [Y_j, min(Y_{j+1}, (k_max+9)/(1-rho_j/2), T_j k_max + 4)] cut into SUB sub-pieces.
# Arithmetic: band070's outward-rounded double intervals (iv.py) and its G-bisection (d3l_A.Gnonneg, mean-value form),
# both imported read-only and unchanged.  Single n, M0 = c n^2 (no n-blocks: the sweep stops at S36's D4L threshold).
# usage: d4p_A.py sweep c lo hi     -> every n in [lo, hi]; last failing n
#        d4p_A.py fail c n          -> certify that some non-empty piece has no grid point (T, lam) at n
#        d4p_A.py pieces c n        -> per piece: empty / (T, lam) used
import sys, os, math, time
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/band070')
from fractions import Fraction as F
from iv import I, cv, sqrt, cbrt, imin, imax, pos
import d3l_A as A0
Q, DL, UU, EE, KEX, CV, KAP, C4, YCAP = 4, F(8, 35), 16, 15, 1, F(3, 2), 9, F(6, 7), F(7, 4)
KC = (F(71, 20), 14); CMIN = F(24, 49); H = F(1, 20); SUB = 2
TG = [F(i, 100) for i in range(150, 451)]; LAMS = [F(i, 8) for i in range(9)]
TAB = os.environ.get('VVS_TABLE', '/path/to/erdos-708/results/hall_dec3/d4low/vvs_q4.txt')
RHO = {}
for line in open(TAB):
    if not line.startswith('#'):
        s_, r_ = line.split()[:2]; RHO[F(s_)] = F(r_)
def rho_of(s): return RHO.get(s, C4) if s <= max(RHO) else C4
KAPU = 14; UT = {}
def u_of(s): return UT[s] if s in UT else None
def kcount(rho, sb, Ya):
    b = (1 - cv(rho) / 2) * Ya - 9; u = u_of(sb)
    return b if u is None else imax(b, cv(u) * Ya - KAPU)
def ytop_count(rho, sb, kmax):
    b = (kmax + 9) / (1 - cv(rho) / 2); u = u_of(sb)
    return b if u is None else imin(b, (kmax + KAPU) / cv(u))

def base(c, n):
    M = cv(c * n * n); nI = cv(n); kmax = cv(n + KEX)
    sig = sqrt(M / kmax); X = 1 / cbrt(M); eta = imin(1 / sig, X / (1 - X)); A = 1 + eta
    tau = M / (2 * nI); yo = M / (2 * nI - 1); m0 = cbrt(M)
    klo = imax(cv(KC[0]) * yo - KC[1], yo)
    return dict(c=c, n=nI, nn=n, M=M, kmax=kmax, A=A, tau=tau, yo=yo, m0=m0, klo=klo, sM=sqrt(M),
                cap=cv(YCAP) * (kmax + KAP))

def pieces(p):
    out = []; j = 0
    while True:
        sa = 4 + j * H; sb = sa + H; Ya = cv(sa) * p['yo']
        if Ya.lo >= p['cap'].hi: break
        out.append((j, sa, sb, rho_of(sb), Ya, cv(sb) * p['yo'])); j += 1
    return out

def empty(p, pc):
    j, sa, sb, rho, Ya, Yb = pc
    klo_j = imax(p['klo'], kcount(rho, sb, Ya))
    return klo_j.lo >= p['kmax'].hi, klo_j

def case1(p, pc, T, cert=False):
    """Case 1 on the piece.  Without cert: True if certified to hold (some V-option).  With cert: True if certified
    to fail for both V-options."""
    assert p['c'] >= CMIN
    j, sa, sb, rho, Ya, Yb = pc
    A, tau, m0, M, n, kmax = p['A'], p['tau'], p['m0'], p['M'], p['n'], p['kmax']
    ell = Ya; d = ell - Q; klo_j = empty(p, pc)[1]
    if cert:
        if m0.lo > d.hi or A.lo > 2: return True
    elif not (m0.hi <= d.lo and A.hi <= 2): return False
    X = 1.0 / float(T)
    if cert: X = float((I(1.0) / cv(T)).lo)
    res = []
    for opt in ('cap', 'piece', 'ucap'):
        worst = -1.0; viol = False
        for br in ('tau', 'm0'):
            t = tau if br == 'tau' else m0
            tM = 1 / (2 * n) if br == 'tau' else m0 / M
            A2 = A.sq(); t2 = t.sq()
            P0 = A2 / t2 + A2 * tM
            P1 = 1 - 2 * d * A2 / t2 + (2 * Q - 1) * A / t + A * tM * (2 * ell - t - 2 * d * A)
            P2 = A2 * d.sq() / t2 - (2 * Q - 1) * A * d / t + Q * (Q - 1) + A * d * tM * (A * d - 2 * ell + t)
            if br == 'tau': P2 = P2 + cv(rho) * ell
            for k in (klo_j, kmax):
                a0 = k * P0; a1 = P1; a2 = P2 / k
                if br == 'm0':
                    if opt == 'ucap' and u_of(sb) is None: a2 = a2 + cv(rho) * Yb / k
                    elif opt == 'ucap': a2 = a2 + cv(rho) / cv(u_of(sb)) + cv(rho) * KAPU / (cv(u_of(sb)) * k)
                    else: a2 = a2 + ((cv(CV) + cv(CV * KAP) / k) if opt == 'cap' else cv(rho) * Yb / k)
                if not cert:
                    worst = max(worst, A0.qsup(a0, a1, a2, X))
                else:
                    xs = [0.0, X]; g0, g1, g2 = a0.mid(), a1.mid(), a2.mid()
                    if g2 < 0 and 0 < -g1 / (2 * g2) < X: xs.append(-g1 / (2 * g2))
                    for x in xs:
                        if (a0 + a1 * x + a2 * (I(x) * x)).lo >= 1: viol = True
        res.append(worst < 1 if not cert else viol)
    return any(res) if not cert else all(res)

def case2(p, pc, T, lam, cert=False):
    j, sa, sb, rho, Ya_, Yb_ = pc
    n, M, tau, m0, A, kmax, sM = p['n'], p['M'], p['tau'], p['m0'], p['A'], p['kmax'], p['sM']
    lamI = cv(lam); dl = lamI + (1 - lamI) * cv(DL); rho_l = lamI / dl
    E = lamI * (1 + Q) + (1 - lamI) * (EE + 1); U = lamI + (1 - lamI) * UU; b = E - U / 2
    TI = cv(T)
    top = imin(imin(Yb_, ytop_count(rho, sb, kmax)), TI * kmax + Q)
    if top.hi <= Ya_.lo: return (not cert)          # piece empty for Case 2 (y_V < T k + 4 and the cap)
    if top.lo < Ya_.hi: return False if not cert else False   # undecided overlap: no certificate either way
    Ybar = lambda y: A * (TI * kmax + Q - y)
    Zbar = lambda y: Ybar(y) + 2 * rho_l * y
    ulo = sqrt(m0).lo
    for i in range(SUB):
        ya = Ya_ + (top - Ya_) * i / SUB; yb = Ya_ + (top - Ya_) * (i + 1) / SUB
        Yv = Ybar(ya)
        if (Yv.hi if not cert else Yv.lo) <= m0.lo: continue
        th = A0.Psi(imax(Zbar(ya), Zbar(yb)), tau) / (2 * M)
        if not cert and th.hi >= 1: return False
        if cert and th.lo >= 1: return True
        yh = imin(tau, Yv)
        v1 = dl * sqrt(M / yh) * (1 - rho_l * yh * yb / M)
        if not cert and v1.lo < E.hi: return False
        if cert and v1.hi < E.lo: return True
        uh2 = imin(tau, Yv / 2)
        if uh2.hi >= m0.lo and not (cert and uh2.lo < m0.hi):
            uhi = sqrt(uh2).hi if not cert else sqrt(uh2).lo
            for y in (ya, yb):
                Yy, Zy = Ybar(y), Zbar(y)
                if not cert:
                    ok, info = A0.Gnonneg(ulo, uhi, Yy, Zy, sM, dl, U, b)
                    if not ok: return False
                else:
                    for k_ in range(201):
                        u = ulo + (uhi - ulo) * k_ / 200
                        if not (sqrt(m0).hi <= u <= uhi): continue
                        if A0.Gfun(I(u), Yy, Zy, sM, dl, U, b).hi < 0: return True
        need_v = (Yv / 2).hi >= tau.lo if not cert else (Yv / 2).lo >= tau.hi
        if need_v:
            for y in (ya, yb):
                kap = dl * (1 - A0.Psi(Zbar(y), tau) / (2 * M))
                gt = kap * sM * sqrt(tau) - U / 2 * Ybar(y) - b * tau
                if not cert and gt.lo < 0: return False
                if cert and gt.hi < 0: return True
    return True if not cert else False

# ------------------------------------------------------------- float prefilter (proposes (T, lam); not a certificate)
def fl_piece(p, pc, maxT=8):
    j, sa, sb, rho, Ya_, Yb_ = pc
    A, tau, m0, M, n, kmax, sM = (x.mid() for x in (p['A'], p['tau'], p['m0'], p['M'], p['n'], p['kmax'], p['sM']))
    ell = Ya_.mid(); Yb = Yb_.mid(); d = ell - Q; rho = float(rho)
    uf = float(u_of(sb)) if u_of(sb) is not None else None
    klo = max(p['klo'].mid(), (1 - rho / 2) * ell - 9, (uf * ell - KAPU) if uf else -1e300)
    def qmax(a0, a1, a2, X):
        v = [a0, a0 + a1 * X + a2 * X * X]
        if a2 < 0 and 0 < -a1 / (2 * a2) < X: v.append(a0 - a1 * a1 / (4 * a2))
        return max(v)
    def c1(T):
        X = 1 / T; best = 9
        for opt in (0, 1, 2):
            w = 0
            for t, tM in ((tau, 1 / (2 * n)), (m0, m0 / M)):
                P0 = A * A / t ** 2 + A * A * tM; P1 = 1 - 2 * d * A * A / t ** 2 + 7 * A / t + A * tM * (2 * ell - t - 2 * d * A)
                P2 = A * A * d * d / t ** 2 - 7 * A * d / t + 12 + A * d * tM * (A * d - 2 * ell + t) + (rho * ell if t == tau else 0)
                for k in (klo, kmax):
                    a2 = P2 / k + ((1.5 * (1 + 9 / k) if opt == 0 else (rho * Yb / k if (opt == 1 or not uf) else rho * (k + KAPU) / (uf * k))) if t == m0 else 0)
                    w = max(w, qmax(k * P0, P1, a2, X))
            best = min(best, w)
        return best < 1 - 1e-9
    def Ps(Z): return Z * Z / 4 - max(0, Z / 2 - tau) ** 2
    def c2(T, lam):
        dl = lam + (1 - lam) * float(DL); rl = lam / dl; E = 5 * lam + 16 * (1 - lam); U = lam + 16 * (1 - lam); b = E - U / 2
        top = min(Yb, (kmax + 9) / (1 - rho / 2), ((kmax + KAPU) / uf) if uf else 1e300, T * kmax + Q)
        if top <= ell: return True
        Ybar = lambda y: A * (T * kmax + Q - y); Zbar = lambda y: Ybar(y) + 2 * rl * y
        G = lambda u, Y, Z: dl * (sM * u - Z * u ** 3 / (2 * sM) + u ** 5 / (2 * sM)) - U / 2 * Y - b * u * u
        for i in range(SUB):
            ya = ell + (top - ell) * i / SUB; yb = ell + (top - ell) * (i + 1) / SUB; Yv = Ybar(ya)
            if Yv <= m0: continue
            if Ps(max(Zbar(ya), Zbar(yb))) / (2 * M) >= 1 - 1e-9: return False
            yh = min(tau, Yv)
            if dl * math.sqrt(M / yh) * (1 - rl * yh * yb / M) < E * (1 + 1e-9): return False
            uh2 = min(tau, Yv / 2)
            if uh2 >= m0:
                ul, uh = math.sqrt(m0), math.sqrt(uh2)
                for k_ in range(41):
                    u = ul + (uh - ul) * k_ / 40
                    if G(u, Ybar(ya), Zbar(ya)) < 1e-9 * sM * u or G(u, Ybar(yb), Zbar(yb)) < 1e-9 * sM * u: return False
            if Yv / 2 >= tau:
                for y in (ya, yb):
                    if dl * (1 - Ps(Zbar(y)) / (2 * M)) * sM * math.sqrt(tau) - U / 2 * Ybar(y) - b * tau < 0: return False
        return True
    out = []
    for T in TG:
        if not c1(float(T)): continue
        for lam in sorted(LAMS, reverse=True):
            if c2(float(T), float(lam)): out.append((T, lam))
        if len(out) >= maxT: break
    return out

def check_n(c, n, detail=False):
    p = base(c, n); used = []; ok_all = True
    for pc in pieces(p):
        e, _ = empty(p, pc)
        if e: used.append((pc[0], 'empty')); continue
        got = None
        for T, lam in fl_piece(p, pc):
            if case1(p, pc, T) and case2(p, pc, T, lam): got = (T, lam); break
        used.append((pc[0], got))
        if got is None:
            ok_all = False
            if not detail: break
    return ok_all, used

def certify_fail(c, n):
    """True if some non-empty piece is certified to have no passing grid point."""
    p = base(c, n); found = []
    for pc in pieces(p):
        if empty(p, pc)[0]: continue
        if empty(p, pc)[1].hi >= p['kmax'].lo and not empty(p, pc)[0]: continue  # borderline: skip
        allfail = True
        for T in TG:
            if case1(p, pc, T, cert=True): continue
            if all(case2(p, pc, T, lam, cert=True) for lam in LAMS): continue
            allfail = False; break
        if allfail: found.append(pc[0])
        if found: break
    return found

if __name__ == '__main__':
    mode = sys.argv[1]; c = F(sys.argv[2]); t0 = time.time()
    assert c >= CMIN
    if mode == 'sweep':
        lo, hi = int(sys.argv[3]), int(sys.argv[4]); last = None; cnt = {}
        for n in range(lo, hi + 1):
            ok, used = check_n(c, n)
            if not ok: last = n
            else:
                for jj, g in used: cnt['empty' if g == 'empty' else 'cert'] = cnt.get('empty' if g == 'empty' else 'cert', 0) + 1
            if n % 100 == 0: print('  ... n=%d last_fail=%s %.0fs' % (n, last, time.time() - t0), flush=True)
        print('D4P checker A  c=%s  n in [%d, %d]: last failing n = %s (row holds on [%s, %d]); pieces certified %s; %.0f s'
              % (c, lo, hi, last, (last + 1) if last else lo, hi, cnt, time.time() - t0), flush=True)
    elif mode == 'fail':
        n = int(sys.argv[3]); fd = certify_fail(c, n)
        print('D4P checker A  c=%s  n=%d: pieces with every grid point (T in 1.50..4.50 step 0.01, lam in i/8) certified failing: %s; %.0f s'
              % (c, n, fd if fd else 'NONE (not certified failing)', time.time() - t0))
    elif mode == 'pieces':
        n = int(sys.argv[3]); ok, used = check_n(c, n, detail=True)
        print('D4P checker A  c=%s n=%d: %s; pieces: %s; %.1f s' % (c, n, 'PASS' if ok else 'FAIL', used, time.time() - t0))
