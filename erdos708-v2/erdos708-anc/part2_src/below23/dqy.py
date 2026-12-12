# below23: FLOAT estimator (not a certificate) for the D_qL rows of S30 (notes/band070-claude-2026-12-04.md, section 3)
# below the c-ranges where S30's Case 1 shortcut applies, and for new parameter sets (q = 4, k_max = n + 3, better
# Lemma VV constants).  [heuristic] -- floats, grids, no interval arithmetic, no monotonicity in M proved for the
# y-joint variant.
#
# Case 1 ("C1Y", y-joint): S30's Lemma C1Q steps 1-4 and 6-7 unchanged, but step 5 (reduction y_V -> y_m, which needs
#   c_q <= (2 y_m - tau)/(2n), i.e. c >= 4 c_q / (2q - 1)) is replaced by a sup over y in [y_m, y_hi(k, x)]:
#     f_t(x, k, y) = k Phi0 + Phi1 x + Phi2 x^2 / k  with  d = y - q, s = 2y - t,
#     Phi0 = A^2/t^2 + A^2 t/M,  Phi1 = 1 - 2 d A^2/t^2 + (2q-1) A/t + (A t/M)(s - 2 A d),
#     Phi2 = A^2 d^2/t^2 - (2q-1) A d/t + q(q-1) + (A t/M)(A d^2 - s d) + c_q y,
#   y_hi = min(cap(k), q + k/x)  (y_V < Lambda* + q),  cap(k) = (k + q(q+1)/2 - 1)/(1 - c_q/2)  (Lemma VV with c_q).
#   With c_q y in both branches (S30 used c_q * cap in the m0-branch, which is >= this).  Need max over t in {tau, m0},
#   k on a grid of [k_lo, k_max], y on a grid, exact sup over x in [0, min(1/T, k/(y-q))]  < 1.
#   mode 'c1q' instead evaluates at y = y_m only (S30's C1Q; valid only when c >= 4 c_q/(2q-1)).
# Case 2: S30's (C2J) on P = 16 pieces, float, as in d3l_A.fl_cands (unchanged logic).
# usage: dqy.py ROW c n            -> best (T, lam) or FAIL
#        dqy.py ROW c sweep lo hi   -> least n0 in [lo, hi] such that every sampled n >= n0 passes (bisection on a
#                                     pass/fail scan with step growing geometrically; float, heuristic)
# ROW in: D2n D3 D3k3 D4 D4k3 D3v D4v D3k3v D4k3v D2c D1  (v = improved VV constant c3 = 20/31, c4 = 6/7, searched
#   infima, NOT proved);  env MODE=c1q to use S30's shortcut.
import sys, math, os
ROWS = {
  'D1':   dict(q=1, dl=1/2,  u=2,  e=1,  kex=1, cq=0.0,  ym='sqrt', klo='ym'),
  'D2c':  dict(q=1, dl=1/2,  u=2,  e=1,  kex=3, cq=0.0,  ym=2.0,   klo='ym'),
  'D2n':  dict(q=2, dl=1/3,  u=4,  e=3,  kex=3, cq=2/5,  ym=2.0,   klo=(2.0, 2)),
  'D3':   dict(q=3, dl=4/15, u=8,  e=7,  kex=1, cq=4/5,  ym=3.0,   klo=(8/3, 6)),
  'D3k3': dict(q=3, dl=4/15, u=8,  e=7,  kex=3, cq=4/5,  ym=3.0,   klo=(8/3, 6)),
  'D4':   dict(q=4, dl=8/35, u=16, e=15, kex=1, cq=6/5,  ym=4.0,   klo=(71/20, 14)),
  'D4k3': dict(q=4, dl=8/35, u=16, e=15, kex=3, cq=6/5,  ym=4.0,   klo=(71/20, 14)),
}
for nm in ('D3', 'D3k3'): ROWS[nm + 'v'] = dict(ROWS[nm], cq=20/31)
for nm in ('D4', 'D4k3'): ROWS[nm + 'v'] = dict(ROWS[nm], cq=6/7)
TG = [i / 100 for i in range(120, 601, 2)]
LAMS = [i / 8 for i in range(9)]
P = 16
MODE = os.environ.get('MODE', 'c1y')

def setup(R, c, n):
    M = c * n * n; kmax = n + R['kex']; q = R['q']
    sig = math.sqrt(M / kmax); X = M ** (-1 / 3)
    A = 1 + min(1 / sig, X / (1 - X)); tau = M / (2 * n); yo = M / (2 * n - 1); m0 = M ** (1 / 3)
    ym = math.sqrt(M) if R['ym'] == 'sqrt' else R['ym'] * yo
    klo = ym if R['klo'] == 'ym' else max(R['klo'][0] * yo - R['klo'][1], yo)
    cap = lambda k: (k + q * (q + 1) / 2 - 1) / (1 - R['cq'] / 2)
    return dict(M=M, kmax=kmax, q=q, A=A, tau=tau, yo=yo, m0=m0, ym=ym, klo=klo, cap=cap, sM=math.sqrt(M), n=n)

def qmax(a0, a1, a2, X):
    v = [a0, a0 + a1 * X + a2 * X * X]
    if a2 < 0 and 0 < -a1 / (2 * a2) < X: v.append(a0 - a1 * a1 / (4 * a2))
    return max(v)

def c1(R, p, T, ny=48, nk=6):
    q, A, M, ym, m0 = p['q'], p['A'], p['M'], p['ym'], p['m0']
    if m0 > ym - q or A > 2: return 99.0
    worst = 0.0
    ks = [p['klo'] + (p['kmax'] - p['klo']) * i / (nk - 1) for i in range(nk)]
    for t in (p['tau'], m0):
        tM = t / M; P0 = A * A / (t * t) + A * A * tM
        for k in ks:
            yhi = p['cap'](k) if MODE == 'c1y' else ym
            ys = [ym + (yhi - ym) * j / ny for j in range(ny + 1)] if yhi > ym else [ym]
            for y in ys:
                d = y - q; s = 2 * y - t
                P1 = 1 - 2 * d * A * A / (t * t) + (2 * q - 1) * A / t + A * tM * (s - 2 * A * d)
                P2 = A * A * d * d / (t * t) - (2 * q - 1) * A * d / t + q * (q - 1) + A * tM * (A * d * d - s * d) + R['cq'] * y
                if MODE == 'c1q' and t == m0: P2 = P2 - R['cq'] * y + R['cq'] * p['cap'](p['kmax'])   # S30: c_V (k + kappa) at kmax (upper)
                X = 1 / T if d <= 0 else min(1 / T, k / d)
                worst = max(worst, qmax(k * P0, P1, P2 / k, X))
    return worst

def c2(R, p, T, lam):
    q, A, M, ym, m0, tau, kmax, sM = p['q'], p['A'], p['M'], p['ym'], p['m0'], p['tau'], p['kmax'], p['sM']
    dl = lam + (1 - lam) * R['dl']; rho = lam / dl
    E = (1 + q) * lam + (R['e'] + 1) * (1 - lam); U = lam + R['u'] * (1 - lam); b = E - U / 2
    ymax = min(p['cap'](kmax), T * kmax + q)
    Yb = lambda y: A * (T * kmax + q - y); Zb = lambda y: Yb(y) + 2 * rho * y
    Ps = lambda Z: Z * Z / 4 - max(0, Z / 2 - tau) ** 2
    G = lambda u, Y, Z: dl * (sM * u - Z * u ** 3 / (2 * sM) + u ** 5 / (2 * sM)) - U / 2 * Y - b * u * u
    if ymax <= ym: return True
    for j in range(P):
        ya = ym + (ymax - ym) * j / P; yb = ym + (ymax - ym) * (j + 1) / P; Ya = Yb(ya)
        if Ya <= m0: continue
        if Ps(max(Zb(ya), Zb(yb))) / (2 * M) >= 1: return False
        yh = min(tau, Ya)
        if dl * math.sqrt(M / yh) * (1 - rho * yh * yb / M) < E: return False
        uh2 = min(tau, Ya / 2)
        if uh2 >= m0:
            ul, uh = math.sqrt(m0), math.sqrt(uh2)
            for i in range(41):
                u = ul + (uh - ul) * i / 40
                if G(u, Yb(ya), Zb(ya)) < 0 or G(u, Yb(yb), Zb(yb)) < 0: return False
        if Ya / 2 >= tau:
            for y in (ya, yb):
                if dl * (1 - Ps(Zb(y)) / (2 * M)) * sM * math.sqrt(tau) - U / 2 * Yb(y) - b * tau < 0: return False
    return True

def ok(R, c, n):
    p = setup(R, c, n)
    if p['klo'] >= p['kmax']: return ('vacuous', 'k_lo >= k_max')   # the K-lemma alone already excludes the type
    for T in TG:
        if c1(R, p, T) >= 1: continue
        for lam in LAMS:
            if c2(R, p, T, lam): return (T, lam)
    return None

def sweep(R, c, lo, hi):
    """scan n = lo.. with step ~ n/200 (geometric), return the least n0 such that every scanned n >= n0 passes,
    then refine n0 by unit steps downward.  Heuristic (no monotonicity in n assumed or proved)."""
    n = lo; last_fail = None; pts = []
    while n <= hi:
        r = ok(R, c, n); pts.append((n, r is not None))
        if r is None: last_fail = n
        n += max(1, n // 200)
    if last_fail is None: return lo, pts
    if last_fail >= pts[-1][0]: return None, pts
    # refine between last_fail and the next scanned n
    nxt = [m for m, _ in pts if m > last_fail][0]
    for m in range(nxt - 1, last_fail, -1):
        if ok(R, c, m) is None: return m + 1, pts
    return last_fail + 1, pts

if __name__ == '__main__':
    R = ROWS[sys.argv[1]]; c = eval(sys.argv[2])
    if sys.argv[3] == 'sweep':
        n0, pts = sweep(R, c, int(sys.argv[4]), int(sys.argv[5]))
        print('%s c=%.6f mode=%s: float n0 = %s (scanned %d n in [%s, %s])' % (sys.argv[1], c, MODE, n0, len(pts), sys.argv[4], sys.argv[5]), flush=True)
    else:
        n = int(sys.argv[3]); print(sys.argv[1], c, n, MODE, ok(R, c, n))
