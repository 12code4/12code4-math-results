# lever050 (Claude, 2026-12-05): checker A for row D4P-VVu with the SPLIT BY R lever (notes/lever050-claude-2026-12-05.md).
# A COPY of half/dqpu_A.py (unchanged) with these changes only:
#   * KEX is a module global set by the driver (1: S38's row, k <= n+1, step-5 guard c >= 24/49; 3: half note's row,
#     k <= n+3, guard (P5)), as in half/d4pu_A.py and half/dqpu_A.py respectively.
#   * case2 / fl_piece take (om, xe): Z-bar = Y-bar + 2 rho_l om y and the r = 1 term rho_l om (Lemma OV: the class-V
#     overlap is < om s_i y_i y_V / M + 7 when R(V) > r, om = 1 - r/4), and E = lam (1 + q + xe) + (1 - lam)(e + 1), xe = 3.
#   * piece_split: a piece that fails as in dqpu_A may pass split at r = i/200 < rho_j:
#       Part A (R <= r): the piece tuple with rho_j -> min(rho_j, r) (every use of rho_j: counts, Case 1, top, (P5));
#       Part B (R > r) : Case 1 unchanged, Case 2 with om = 1 - r/4, xe = 3; each part its own (T, lam).
# --- original header follows
# half, VVu builder 2026-12-05: checker A for row D4P with the Lemma VVu union count (notes/vvu-claude-2026-12-05.md,
# section 5).  A COPY of half/dqp_A.py (which is unchanged) with exactly these changes:
#   * the count (a'), k > (1 - rho_j/2) y_V - 9 (second Bonferroni), is joined by the exact-union count
#       (a_u)  k > u_j y_V - KAPU,  KAPU = 14,  u_j = u4(s_{j+1}) from a Lemma VVu table (no union term above the table);
#     both are valid, the checker uses their max in the three count steps:
#       empty piece  : k_lo_j = max(K1 y_o - K0, y_o, (1 - rho_j/2) Y_j - 9, u_j Y_j - 14) >= k_max
#       Case 1 k-range: k in {k_lo_j, k_max} with the same k_lo_j
#       Case 2 top   : min(Y_{j+1}, (k_max + 9)/(1 - rho_j/2), (k_max + 14)/u_j, T_j k_max + q)
#   * Case 1, m0-branch: a third option for the V-V term, rho_j y_V < rho_j (k + 14)/u_j ('ucap'), besides S36's
#     c_V (k + 9) ('cap') and rho_j Y_{j+1} ('piece'); same form (constant + constant/k), so S30 step 7 applies.
#   * piece width H and the rho / u tables are set by the driver (half/dqpuf.py); q = 4 only.
# The global piece cap (7/4)(k_max + 9) is kept (valid; pieces above it are void either way).
# half: checker A for rows DqP (q = 2, 3, 4 minimal small values, k <= k_max = n + KEX, default KEX = 3) at c <= 1/2.
# Note: notes/half-claude-2026-12-04.md, section 3.  Generalises d4low/d4p_A.py (row D4P, S38) to q = 2, 3, 4 and
# k_max = n + 3, and replaces the global shortcut condition c >= 4 c_q/(2q-1) by the per-piece condition
#   (P5)  rho_j <= Y_j (2 - (2n-1)/(2nq)) / (2n),   Y_j = s_j M0/(2n-1)          (exact Fractions)
# which makes S30's C1Q step 5 (y_V -> lower end of the piece) and step 8 (M -> M0) valid on piece j (note 3.2).
# Pieces [Y_j, Y_{j+1}),  Y_j = s_j y_o(M0),  s_j = q + j/20; rho_j = rho_q(s_{j+1}) (Lemma VVs; tables
# results/hall_dec3/half/vvs_q{2,3}.txt, results/hall_dec3/d4low/vvs_q4.txt; above the table rho = c_q of VV*).
#   empty piece : (1 - rho_j/2) Y_j - KAP >= k_max      (k > (1 - R/2) y_V - KAP, KAP = q(q+1)/2 - 1)
#   Case 1_j    : C1Q (expanded) with y_m -> Y_j, c_q -> rho_j in the tau-branch, m0-branch V-term c_V (k + KAP) or
#                 rho_j Y_{j+1}; k in {k_lo_j, k_max},  k_lo_j = max(K1 y_o - K0, y_o, (1 - rho_j/2) Y_j - KAP)
#   Case 2_j    : C2J on [Y_j, min(Y_{j+1}, (k_max + KAP)/(1 - rho_j/2), T_j k_max + q)], SUB sub-pieces.
# Arithmetic: band070's outward-rounded double intervals (iv.py), its qsup/Psi/Gfun/Gnonneg (d3l_A.py), read-only.
# usage: dqp_A.py q sweep c lo hi | q bsweep c lo hi [W] | q fail c n | q pieces c n
import sys, os, math, time
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/band070')
from fractions import Fraction as F
from iv import I, cv, sqrt, cbrt, imin, imax, pos
import d3l_A as A0
RES = '/path/to/erdos-708/results/hall_dec3'
# q: (delta_min, u, e, c_q (VV*), ycap = 1/(1 - c_q/2), KAP = q(q+1)/2 - 1, (K1, K0) window bound k > K1 y_o - K0, table)
PAR = {2: (F(1, 3), 4, 3, F(2, 5), F(5, 4), 2, (F(2), 2), RES + '/half/vvs_q2.txt'),
       3: (F(4, 15), 8, 7, F(20, 31), F(31, 21), 5, (F(8, 3), 6), RES + '/half/vvs_q3.txt'),
       4: (F(8, 35), 16, 15, F(6, 7), F(7, 4), 9, (F(71, 20), 14), RES + '/d4low/vvs_q4.txt')}
Q = int(os.environ.get('Q', '4')); KEX = int(os.environ.get('KEX', '3')); CMIN = F(24, 49)
H = F(1, 20); SUB = 2
TG = [F(i, 100) for i in range(150, 451)]; LAMS = [F(i, 8) for i in range(9)]
def setq(q):
    global Q, DL, UU, EE, CQ, YCAP, KAP, KC, CV, RHO
    Q = q; DL, UU, EE, CQ, YCAP, KAP, KC, tab = PAR[q]; CV = CQ * YCAP
    assert YCAP == 1 / (1 - CQ / 2) and KAP == q * (q + 1) // 2 - 1
    RHO = {}
    for line in open(tab):
        if not line.startswith('#'):
            s_, r_ = line.split()[:2]; RHO[F(s_)] = F(r_)
setq(Q)
def rho_of(s): return RHO.get(s, CQ) if s <= max(RHO) else CQ
KAPU = 14; UT = {}                       # Lemma VVu table s -> u4(s) (set by the driver)
def u_of(s): return UT[s] if s in UT else None
def kcount(rho, sb, Ya):
    """lower bound for k on a piece from the counts (a') and (a_u), interval arithmetic."""
    b = (1 - cv(rho) / 2) * Ya - KAP; u = u_of(sb)
    return b if u is None else imax(b, cv(u) * Ya - KAPU)
def ytop_count(rho, sb, kmax):
    b = (kmax + KAP) / (1 - cv(rho) / 2); u = u_of(sb)
    return b if u is None else imin(b, (kmax + KAPU) / cv(u))

def base(c, n, n2=None):
    """quantities at M0 = c n^2 for one n, or (n2 given) enclosures valid for every n in [n, n2] (n-block)."""
    n2 = n if n2 is None else n2
    M = I(cv(c * n * n).lo, cv(c * n2 * n2).hi); nI = I(float(n), float(n2)); kmax = nI + KEX
    sig = sqrt(M / kmax); X = 1 / cbrt(M); eta = imin(1 / sig, X / (1 - X)); A = 1 + eta
    tau = M / (2 * nI); yo = M / (2 * nI - 1); m0 = cbrt(M)
    klo = imax(cv(KC[0]) * yo - KC[1], yo)
    return dict(c=c, n=nI, nn=n, nn2=n2, M=M, kmax=kmax, A=A, tau=tau, yo=yo, m0=m0, klo=klo, sM=sqrt(M),
                cap=cv(YCAP) * (kmax + KAP))

def pieces(p):
    out = []; j = 0
    while True:
        sa = Q + j * H; sb = sa + H; Ya = cv(sa) * p['yo']
        if Ya.lo >= p['cap'].hi: break
        out.append((j, sa, sb, rho_of(sb), Ya, cv(sb) * p['yo'])); j += 1
    return out

def Psi(Z, tau):
    """Psi(Z) = max_{0<y<=tau} y(Z - y) = Z^2/4 (Z <= 2 tau) or tau (Z - tau) (Z > 2 tau); nondecreasing in Z and in
    tau, so the enclosure is [Psi(Z.lo, tau.lo), Psi(Z.hi, tau.hi)] (avoids the dependency loss of Z^2/4 - (Z/2-tau)^2)."""
    def pt(z, t):
        z, t = I(max(z, 0.0)), I(t)
        return z.sq() / 4 if (z / 2).hi <= t.lo else (t * (z - t) if (z / 2).lo >= t.hi else imax(z.sq() / 4 - pos(z / 2 - t).sq(), I(0.0)))
    return I(pt(Z.lo, tau.lo).lo, pt(Z.hi, tau.hi).hi)

def p5(p, pc):
    """(P5): rho_j <= Y_j (2 - (2n-1)/(2nq)) / (2n), Y_j = s_j c n^2/(2n-1).  Exact Fractions for one n; for an
    n-block the interval enclosure over the block (valid for every n in it)."""
    j, sa, sb, rho, Ya, Yb = pc
    n, c = p['nn'], p['c']
    if p['nn2'] == n:
        Y = sa * c * n * n / (2 * n - 1)
        return rho <= Y * (2 - F(2 * n - 1, 2 * n * Q)) / (2 * n)
    nI = p['n']; rhs = Ya * (2 - (2 * nI - 1) / (2 * nI * Q)) / (2 * nI)
    return cv(rho).hi <= rhs.lo

def guard(p, pc):
    """step-5/8 condition: S38's global c >= 24/49 for KEX = 1 (d4pu_A asserts it), per-piece (P5) for KEX = 3."""
    if KEX == 1:
        assert p['c'] >= CMIN; return True
    return p5(p, pc)

def empty(p, pc):
    j, sa, sb, rho, Ya, Yb = pc
    klo_j = imax(p['klo'], kcount(rho, sb, Ya))
    return klo_j.lo >= p['kmax'].hi, klo_j

def case1(p, pc, T, cert=False):
    """Without cert: True if certified to hold (some V-option).  With cert: True if certified to fail (both options)."""
    j, sa, sb, rho, Ya, Yb = pc
    if not guard(p, pc): return cert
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
                    if opt == 'ucap' and u_of(sb) is None: a2 = a2 + cv(rho) * Yb / k          # no table: same as 'piece'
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

def case2(p, pc, T, lam, cert=False, om=1, xe=0):
    j, sa, sb, rho, Ya_, Yb_ = pc
    n, M, tau, m0, A, kmax, sM = p['n'], p['M'], p['tau'], p['m0'], p['A'], p['kmax'], p['sM']
    lamI = cv(lam); dl = lamI + (1 - lamI) * cv(DL); rho_l = lamI / dl * cv(F(om))
    E = lamI * (1 + Q + xe) + (1 - lamI) * (EE + 1); U = lamI + (1 - lamI) * UU; b = E - U / 2
    TI = cv(T)
    top = imin(imin(Yb_, ytop_count(rho, sb, kmax)), TI * kmax + Q)
    if top.hi <= Ya_.lo: return (not cert)          # piece empty for Case 2 (every n of the block)
    if cert and top.lo < Ya_.hi: return False       # undecided overlap: no failure certificate
    Ybar = lambda y: A * (TI * kmax + Q - y)
    Zbar = lambda y: Ybar(y) + 2 * rho_l * y
    ulo = sqrt(m0).lo
    # (non-cert) sub-pieces with exact float endpoints covering [Ya_.lo, top.hi], which contains the Case-2 range
    # [Y_j(n), top(n)] of every n of the block; covering more than the range only adds conditions.
    y0, y1 = Ya_.lo, top.hi
    for i in range(SUB):
        if not cert:
            ya = I(y0 + (y1 - y0) * i / SUB) if i else I(y0); yb = I(y0 + (y1 - y0) * (i + 1) / SUB) if i + 1 < SUB else I(y1)
        else:
            ya = Ya_ + (top - Ya_) * i / SUB; yb = Ya_ + (top - Ya_) * (i + 1) / SUB
        Yv = Ybar(ya)
        if (Yv.hi if not cert else Yv.lo) <= m0.lo: continue
        th = Psi(imax(Zbar(ya), Zbar(yb)), tau) / (2 * M)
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
                kap = dl * (1 - Psi(Zbar(y), tau) / (2 * M))
                gt = kap * sM * sqrt(tau) - U / 2 * Ybar(y) - b * tau
                if not cert and gt.lo < 0: return False
                if cert and gt.hi < 0: return True
    return True if not cert else False

# ------------------------------------------------------------- float prefilter (proposes (T, lam); not a certificate)
def fl_piece(p, pc, maxT=8, om=1, xe=0):
    j, sa, sb, rho, Ya_, Yb_ = pc
    A, tau, m0, M, n, kmax, sM = (x.mid() for x in (p['A'], p['tau'], p['m0'], p['M'], p['n'], p['kmax'], p['sM']))
    ell = Ya_.mid(); Yb = Yb_.mid(); d = ell - Q; rho = float(rho); cvf = float(CV); dlf = float(DL)
    uf = float(u_of(sb)) if u_of(sb) is not None else None
    klo = max(p['klo'].mid(), (1 - rho / 2) * ell - KAP, (uf * ell - KAPU) if uf else -1e300)
    def qmax(a0, a1, a2, X):
        v = [a0, a0 + a1 * X + a2 * X * X]
        if a2 < 0 and 0 < -a1 / (2 * a2) < X: v.append(a0 - a1 * a1 / (4 * a2))
        return max(v)
    def c1(T):
        X = 1 / T; best = 9
        for opt in (0, 1, 2):
            w = 0
            for t, tM in ((tau, 1 / (2 * n)), (m0, m0 / M)):
                P0 = A * A / t ** 2 + A * A * tM
                P1 = 1 - 2 * d * A * A / t ** 2 + (2 * Q - 1) * A / t + A * tM * (2 * ell - t - 2 * d * A)
                P2 = (A * A * d * d / t ** 2 - (2 * Q - 1) * A * d / t + Q * (Q - 1) + A * d * tM * (A * d - 2 * ell + t)
                      + (rho * ell if t == tau else 0))
                for k in (klo, kmax):
                    a2 = P2 / k + ((cvf * (1 + KAP / k) if opt == 0 else (rho * Yb / k if (opt == 1 or not uf) else rho * (k + KAPU) / (uf * k))) if t == m0 else 0)
                    w = max(w, qmax(k * P0, P1, a2, X))
            best = min(best, w)
        return best < 1 - 1e-9
    def Ps(Z): return Z * Z / 4 - max(0, Z / 2 - tau) ** 2
    def c2(T, lam):
        dl = lam + (1 - lam) * dlf; rl = lam / dl * float(om); E = (1 + Q + xe) * lam + (EE + 1) * (1 - lam); U = lam + UU * (1 - lam); b = E - U / 2
        top = min(Yb, (kmax + KAP) / (1 - rho / 2), ((kmax + KAPU) / uf) if uf else 1e300, T * kmax + Q)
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
    # T1 = least grid T passing Case 1 (floats); T2 = largest grid T passing Case 2 for some lam (binary search,
    # Case 2 gets harder as T grows); candidates ordered from the middle of [T1, T2] outwards (robust to the
    # interval widening of n-blocks).  Floats only: every candidate is re-checked with intervals.
    i1 = next((i for i, T in enumerate(TG) if c1(float(T))), None)
    if i1 is None: return []
    def ok2(i): return any(c2(float(TG[i]), float(l)) for l in LAMS)
    if not ok2(i1): return []
    lo_, hi_ = i1, len(TG) - 1
    if not ok2(hi_):
        while hi_ - lo_ > 1:
            mid = (lo_ + hi_) // 2
            if ok2(mid): lo_ = mid
            else: hi_ = mid
        i2 = lo_
    else: i2 = hi_
    im = (i1 + i2) // 2; order = [im]
    for dd in range(1, i2 - i1 + 1):
        for i in (im - dd, im + dd):
            if i1 <= i <= i2: order.append(i)
    out = []
    for i in order:
        T = TG[i]
        if not c1(float(T)): continue
        for lam in sorted(LAMS, reverse=True):
            if c2(float(T), float(lam)): out.append((T, lam)); break
        if len(out) >= maxT: break
    return out

def check_n(c, n, detail=False, n2=None, cache=None):
    p = base(c, n, n2); used = []; ok_all = True
    for pc in pieces(p):
        e, _ = empty(p, pc)
        if e: used.append((pc[0], 'empty')); continue
        got = None
        if guard(p, pc):
            tried = []
            if cache is not None and pc[0] in cache:
                T, lam = cache[pc[0]]; tried.append((T, lam))
                if case1(p, pc, T) and case2(p, pc, T, lam): got = (T, lam)
            if got is None:
                if n2 is not None and n2 != n:          # prefilter at the block's midpoint
                    pm = base(c, (n + n2) // 2)
                    pcm = [x for x in pieces(pm) if x[0] == pc[0]]
                    cands = fl_piece(pm, pcm[0]) if pcm else []
                else:
                    cands = fl_piece(p, pc)
                for T, lam in cands:
                    if (T, lam) in tried: continue
                    if case1(p, pc, T) and case2(p, pc, T, lam): got = (T, lam); break
            if got is not None and cache is not None: cache[pc[0]] = got
        used.append((pc[0], got))
        if got is None:
            ok_all = False
            if not detail: break
    return ok_all, used

def bsweep(c, lo, hi, W=2000, out=sys.stdout):
    """every n in [lo, hi]: n-blocks of width max(1, n // W) above 3000 (single n below), halved on failure."""
    t0 = time.time(); last = None; n = lo; nblk = 0; cache = {}
    while n <= hi:
        w = 1 if n < 3000 else max(1, n // W)
        st = [(n, min(hi, n + w - 1))]
        while st:
            a, b_ = st.pop(); nblk += 1
            ok, used = check_n(c, a, n2=b_, cache=cache)
            if ok: continue
            if a == b_: last = a if last is None or a > last else last; continue
            m = (a + b_) // 2; st.append((m + 1, b_)); st.append((a, m))
        n = min(hi, n + w - 1) + 1
        if nblk % 1000 == 0: print('  ... n=%d blocks=%d last_fail=%s %.0fs' % (n, nblk, last, time.time() - t0), file=out, flush=True)
    return last, nblk, time.time() - t0

def certify_fail(c, n):
    """Non-empty pieces certified to have no passing grid point (first one found)."""
    p = base(c, n); found = []
    for pc in pieces(p):
        e, kl = empty(p, pc)
        if e or kl.hi >= p['kmax'].lo: continue          # empty or borderline: skip
        allfail = True
        for T in TG:
            if case1(p, pc, T, cert=True): continue
            if all(case2(p, pc, T, lam, cert=True) for lam in LAMS): continue
            allfail = False; break
        if allfail: found.append(pc[0]); break
    return found


# ------------------------------------------------------------- the split-by-R lever (lever050)
RD = 200                                  # r grid i/RD
OMX = 3                                   # Lemma OV's extra constant (7 = q + 3 for q = 4)
def withr(pc, r):
    j, sa, sb, rho, Ya, Yb = pc
    return (j, sa, sb, min(rho, r), Ya, Yb)
def partA_ok(p, pcA, T, lam):
    return empty(p, pcA)[0] or (guard(p, pcA) and case1(p, pcA, T) and case2(p, pcA, T, lam))
def partB_ok(p, pc, r, T, lam):
    return guard(p, pc) and case1(p, pc, T) and case2(p, pc, T, lam, om=1 - r / 4, xe=OMX)
def piece_split(p, pc, maxtry=4):
    """('s', r, gA, gB) with gA = 'empty' or (T, lam) for Part A (R <= r) and gB = (T, lam) for Part B (R > r), every
    part certified with intervals; None if not found.  r = i/RD < rho_j: the largest grid r at which the float
    prefilter passes Part A (bisection; Part A gets easier as r falls, Part B harder), then up to maxtry smaller r."""
    rho = pc[3]; imax = int(rho * RD)
    if F(imax, RD) >= rho: imax -= 1
    if imax < 0: return None
    def fA(i):
        pcA = withr(pc, F(i, RD))
        if empty(p, pcA)[0]: return ['empty']
        return fl_piece(p, pcA, maxT=3)
    if not fA(0): return None
    lo_, hi_ = 0, imax
    if fA(hi_): lo_ = hi_
    else:
        while hi_ - lo_ > 1:
            m = (lo_ + hi_) // 2
            if fA(m): lo_ = m
            else: hi_ = m
    for i in range(lo_, max(-1, lo_ - maxtry), -1):
        r = F(i, RD); pcA = withr(pc, r)
        cB = fl_piece(p, pc, maxT=3, om=1 - r / 4, xe=OMX)
        if not cB: break                         # Part B only gets harder as r falls
        gB = next(((T, lam) for T, lam in cB if partB_ok(p, pc, r, T, lam)), None)
        if gB is None: continue
        if empty(p, pcA)[0]: return ('s', r, 'empty', gB)
        cA = fl_piece(p, pcA, maxT=3)
        gA = next(((T, lam) for T, lam in cA if partA_ok(p, pcA, T, lam)), None)
        if gA is not None: return ('s', r, gA, gB)
    return None

def check_n_split(c, n, detail=False, cache=None):
    """as check_n (single n) with the lever: per piece 'empty', (T, lam), ('s', r, gA, gB) or None (fails)."""
    p = base(c, n); used = []; ok_all = True
    for pc in pieces(p):
        e, _ = empty(p, pc)
        if e: used.append((pc[0], 'empty')); continue
        got = None; cached = cache.get(pc[0]) if cache is not None else None
        if isinstance(cached, tuple) and cached[0] == 's':
            _, r, gA, gB = cached; pcA = withr(pc, r)
            if partB_ok(p, pc, r, *gB) and (empty(p, pcA)[0] or (gA != 'empty' and partA_ok(p, pcA, *gA))):
                got = ('s', r, 'empty' if empty(p, pcA)[0] else gA, gB)
        elif isinstance(cached, tuple):
            if guard(p, pc) and case1(p, pc, cached[0]) and case2(p, pc, cached[0], cached[1]): got = cached
        if got is None and guard(p, pc):
            for T, lam in fl_piece(p, pc):
                if case1(p, pc, T) and case2(p, pc, T, lam): got = (T, lam); break
        if got is None: got = piece_split(p, pc)
        if got is not None and cache is not None: cache[pc[0]] = got
        used.append((pc[0], got))
        if got is None:
            ok_all = False
            if not detail: break
    return ok_all, used

def certify_fail_split(c, n, rs=None, js=None):
    """A non-empty piece and, for every r in rs (default: the grid i/RD < rho_j, plus no split), a part with every
    grid point (T 1.50..4.50, lam i/8) certified failing.  Returns the first such piece or []."""
    p = base(c, n)
    def allfail(pcx, om, xe):
        for T in TG:
            if case1(p, pcx, T, cert=True): continue
            if all(case2(p, pcx, T, lam, cert=True, om=om, xe=xe) for lam in LAMS): continue
            return False
        return True
    for pc in pieces(p):
        if js is not None and pc[0] not in js: continue
        e, kl = empty(p, pc)
        if e or kl.hi >= p['kmax'].lo: continue
        if not allfail(pc, 1, 0): continue
        rho = pc[3]; grid = rs if rs is not None else [F(i, RD) for i in range(int(rho * RD) + 1) if F(i, RD) < rho]
        ok = True
        for r in grid:
            pcA = withr(pc, r); eA, klA = empty(p, pcA)
            if allfail(pc, 1 - r / 4, OMX): continue                       # Part B fails at r
            if not eA and klA.hi < p['kmax'].lo and allfail(pcA, 1, 0): continue   # Part A fails at r
            ok = False; break
        if ok: return [pc[0]]
    return []

if __name__ == '__main__':
    setq(int(sys.argv[1])); mode = sys.argv[2]; c = F(sys.argv[3]); t0 = time.time(); tag = 'D%dP(k<=n+%d)' % (Q, KEX)
    if mode == 'sweep':
        lo, hi = int(sys.argv[4]), int(sys.argv[5]); last = None; cnt = {}
        for n in range(lo, hi + 1):
            ok, used = check_n(c, n)
            if not ok: last = n
            else:
                for jj, g in used: cnt['empty' if g == 'empty' else 'cert'] = cnt.get('empty' if g == 'empty' else 'cert', 0) + 1
            if n % 200 == 0: print('  ... n=%d last_fail=%s %.0fs' % (n, last, time.time() - t0), flush=True)
        print('%s checker A  c=%s  n in [%d, %d]: last failing n = %s (row holds on [%s, %d]); pieces %s; %.0f s'
              % (tag, c, lo, hi, last, (last + 1) if last else lo, hi, cnt, time.time() - t0), flush=True)
    elif mode == 'bsweep':
        lo, hi = int(sys.argv[4]), int(sys.argv[5]); W = int(sys.argv[6]) if len(sys.argv) > 6 else 2000
        last, nb, dt = bsweep(c, lo, hi, W)
        print('%s checker A  c=%s  n in [%d, %d] (n-blocks of width <= n/%d above 3000): last failing n = %s (row holds on [%s, %d]); blocks %d; %.0f s'
              % (tag, c, lo, hi, W, last, (last + 1) if last else lo, hi, nb, dt), flush=True)
    elif mode == 'fail':
        n = int(sys.argv[4]); fd = certify_fail(c, n)
        print('%s checker A  c=%s  n=%d: piece with every grid point (T 1.50..4.50 step 0.01, lam i/8) certified failing: %s; %.0f s'
              % (tag, c, n, fd if fd else 'NONE (not certified failing)', time.time() - t0), flush=True)
    elif mode == 'pieces':
        n = int(sys.argv[4]); ok, used = check_n(c, n, detail=True)
        print('%s checker A  c=%s n=%d: %s; pieces: %s; %.1f s' % (tag, c, n, 'PASS' if ok else 'FAIL', used, time.time() - t0), flush=True)
