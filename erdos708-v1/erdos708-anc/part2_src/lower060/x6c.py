# lower060: row X6C = S23's X6 (V(P) empty, k <= n) with
#   Case 1 (Lemma X6C): Y >= 3 tau: S29's chord (Lemma C1C) with no V-class (Z = Y, unit terms r(r-1)):
#        (A)  max_{t in {tau0, m0}}  n (A^2/t^2 + A^2 t/M0) + max(0, 1 - A/t - A t^2/M0)/T < 1;
#     Y < 3 tau:  k <= Lambda/T and Lambda < 3 tau/(1 - w'):
#        (B)  (1/T) (1 + 3 M1/(2n (M1^(1/3) - 1)^2)/(1 - w'0) + A M1/(2 n^2)) < 1,   M1 = n^2;
#   Case 2 (Lemma X6P): S29's per-class weights (C2P) with Bonferroni E = U = 1, b = 1/2, Z = Y, Yh = T n A:
#        theta = Psi0(Yh)/(2 M0) < 1;  G(u) = sqrt(M0) u - Yh u^3/(2 sqrt M0) + u^5/(2 sqrt M0) - Yh/2 - u^2/2 >= 0 on
#        [m0^(1/2), min(tau0, Yh/2)^(1/2)];  if tau0 <= Yh/2: sqrt(M0 tau0)(1 - theta) - Yh/2 - tau0/2 >= 0.
#   Side: tau0^2 >= 2n (M-monotonicity of the tau-branch), m0 <= tau0, M0 <= M < n^2.
# A at M0 covers every M in [M0, n^2) (note s.3).  Two checkers:  A (iv.py double intervals, expanded form, G >= 0 via
# d3l_A.Gnonneg (mean-value bisection)),  B (mpmath intervals: chord coefficients computed from q(y) = y^2 (Y - y) at the
# two ends, unexpanded k s + k s^2 H(Y/t) over (k, s = 1/Lambda) boxes; G >= 0 by naive interval bisection).
# usage: x6c.py sweep c lo hi | fail c n | Bpass c n T | Bfail c n | Bsample c lo hi count seed T | at n M  (A, least T)
import sys, os, math, time, random
sys.dont_write_bytecode = True
sys.path.insert(0, '/path/to/erdos-708/src/hall_dec3/band070')
from fractions import Fraction as F
from iv import I, cv, sqrt as isqrt, cbrt as icbrt, imin, imax, pos
import d3l_A as A
TG = [F(i, 100) for i in range(110, 451)]

# ------------------------------------------------------------------ checker A
def baseA(n, M0):
    n_ = I(float(n)); M = cv(F(M0)); sig = isqrt(M / n_); m0 = icbrt(M); X = 1 / m0
    eta = imin(1 / sig, X / (1 - X)); Ab = 1 + eta
    om = imin(icbrt((1 + 1 / sig) / M), 1 / (m0 - 1))
    return dict(n=n_, M=M, m0=m0, A=Ab, om=om, tau=M / (2 * n_), sM=isqrt(M), nn=n)
def caseA1(p, T):
    n, M, m0, Ab, tau, om = p['n'], p['M'], p['m0'], p['A'], p['tau'], p['om']
    if not ((tau.sq()).lo >= (2 * n).hi and m0.hi <= tau.lo): return False, 'side'
    Ti = cv(T); w = -1.0
    for t in (tau, m0):
        P0 = Ab.sq() / t.sq() + Ab.sq() * t / M; P1 = 1 - Ab / t - Ab * t.sq() / M
        v = n * P0 + pos(P1) / Ti
        w = max(w, v.hi)
    if w >= 1: return False, ('A', w)
    M1 = cv(F(p['nn'] * p['nn'])); c1 = icbrt(M1)
    vb = (1 + 3 * M1 / (2 * n * (c1 - 1).sq()) / (1 - om) + Ab * M1 / (2 * n.sq())) / Ti
    if vb.hi >= 1: return False, ('B', vb.hi)
    return True, max(w, vb.hi)
def PsiI(Z, tau): return Z.sq() / 4 - pos(Z / 2 - tau).sq()
def caseA2(p, T):
    n, M, m0, Ab, tau, sM = p['n'], p['M'], p['m0'], p['A'], p['tau'], p['sM']
    Yh = cv(T) * n * Ab; th = PsiI(Yh, tau) / (2 * M)
    if th.hi >= 1: return False, ('theta', th.hi)
    uh2 = imin(tau, Yh / 2)
    if uh2.hi >= m0.lo:
        ok, info = A.Gnonneg(isqrt(m0).lo, isqrt(uh2).hi, Yh, Yh, sM, cv(1), cv(1), cv(F(1, 2)))
        if not ok: return False, ('G', info)
    if (Yh / 2).hi >= tau.lo:
        gt = sM * isqrt(tau) * (1 - th) - Yh / 2 - tau / 2
        if gt.lo < 0: return False, ('Gt', gt.lo)
    return True, None
def checkA(n, M0, T):
    p = baseA(n, M0); ok, w = caseA1(p, T)
    if not ok: return False, ('C1', w)
    ok, w = caseA2(p, T)
    return (True, None) if ok else (False, ('C2', w))
def failA(n, M0, T):
    """certified failure of the sufficient condition at T (some sub-condition certainly violated)."""
    p = baseA(n, M0); n_, M, m0, Ab, tau, om, sM = p['n'], p['M'], p['m0'], p['A'], p['tau'], p['om'], p['sM']
    if (tau.sq()).hi < (2 * n_).lo or m0.lo > tau.hi: return True
    Ti = cv(T)
    for t in (tau, m0):
        P0 = Ab.sq() / t.sq() + Ab.sq() * t / M; P1 = 1 - Ab / t - Ab * t.sq() / M
        if (n_ * P0 + pos(P1) / Ti).lo >= 1: return True
    M1 = cv(F(p['nn'] * p['nn'])); c1 = icbrt(M1)
    if ((1 + 3 * M1 / (2 * n_ * (c1 - 1).sq()) / (1 - om) + Ab * M1 / (2 * n_.sq())) / Ti).lo >= 1: return True
    Yh = Ti * n_ * Ab; th = PsiI(Yh, tau) / (2 * M)
    if th.lo >= 1: return True
    uh2 = imin(tau, Yh / 2)
    if uh2.lo > m0.hi:
        ua, ub = isqrt(m0).hi, isqrt(uh2).lo
        for i in range(401):
            u = I(ua + (ub - ua) * i / 400)
            if A.Gfun(u, Yh, Yh, sM, cv(1), cv(1), cv(F(1, 2))).hi < 0: return True
    if (Yh / 2).lo >= tau.hi and (sM * isqrt(tau) * (1 - th) - Yh / 2 - tau / 2).hi < 0: return True
    return False
def leastT(n, M0):
    for T in TG:
        if checkA(n, M0, T)[0]: return T
    return None

# ------------------------------------------------------------------ checker B (mpmath, independent formulas)
from mpmath import iv
iv.dps = 30
def qB(x): return iv.mpf(x.numerator) / x.denominator if isinstance(x, F) else iv.mpf(x)
def loB(x): return x.a
def hiB(x): return x.b
def hullB(a, b): return iv.mpf([lo_(a), hi_(b)])
lo_, hi_ = loB, hiB
class RowB:
    def __init__(s, n, M0):
        s.n = n; s.M = qB(F(M0)); s.sig = iv.sqrt(s.M / n); s.m0 = iv.cbrt(s.M) if hasattr(iv, 'cbrt') else iv.exp(iv.log(s.M) / 3)
        X = 1 / s.m0; e1, e2 = 1 / s.sig, X / (1 - X)
        s.A = 1 + iv.mpf([min(lo_(e1), lo_(e2)), min(hi_(e1), hi_(e2))])
        o1 = iv.exp(iv.log((1 + 1 / s.sig) / s.M) / 3); o2 = 1 / (s.m0 - 1)
        s.om = iv.mpf([min(lo_(o1), lo_(o2)), min(hi_(o1), hi_(o2))])
        s.tau = s.M / (2 * n); s.sM = iv.sqrt(s.M)
    def fval(s, t, k, sv):
        """k sv + k sv^2 H(Y/t), Y = A/sv, H(r) = r(r-1) + (r I + lam Y)/M, with the chord I + lam y of q(y) = y^2 (Y - y)
        through (m0, q(m0)), (tau, q(tau)): lam = Y (tau + m0) - (tau^2 + tau m0 + m0^2), I = m0 tau (tau + m0 - Y);
        multiplied out in sv so that sv -> 0 is harmless."""
        A_, m0, tau, M = s.A, s.m0, s.tau, s.M
        return (k * sv + k * A_ ** 2 / t ** 2 - k * A_ * sv / t + k * A_ * m0 * tau * ((tau + m0) * sv - A_) / (t * M)
                + k * A_ * (A_ * (tau + m0) - sv * (tau ** 2 + tau * m0 + m0 ** 2)) / M)
    def case1(s, T, cert=False):
        n = s.n; Ti = qB(T)
        side = lo_(s.tau ** 2) >= 2 * n and hi_(s.m0) <= lo_(s.tau)
        if not side: return cert
        M1 = iv.mpf(n * n)
        w1 = M1 / (2 * n * (iv.exp(iv.log(M1) / 3) - 1) ** 2)
        vb = (1 + 3 * w1 / (1 - s.om) + s.A * M1 / (2 * n * n)) / Ti        # subcase Y < 3 tau, all M in [M0, n^2)
        if cert and lo_(vb) >= 1: return True
        if not cert and not hi_(vb) < 1: return False
        for t in (s.tau, s.m0):                # subcase Y >= 3 tau: sup over k in [1, n], sv = 1/Lambda in [0, 1/(T k)]
            if cert:
                k = iv.mpf(n); sv = iv.mpf(lo_(1 / (Ti * k)))
                if lo_(s.fval(t, k, sv)) >= 1: return True
                continue
            stack = [(1.0, float(n))]; cnt = 0
            while stack:
                ka, kb = stack.pop(); cnt += 1
                if cnt > 100000: return False
                kI = iv.mpf([ka, kb]); smax = iv.mpf(hi_(1 / (Ti * iv.mpf(ka))))
                # bisect sv in [0, smax] for this k-box
                st2 = [(iv.mpf(0), smax)]; ok = True; c2 = 0
                while st2:
                    a, b = st2.pop(); c2 += 1
                    if c2 > 2000: ok = False; break
                    v = s.fval(t, kI, iv.mpf([lo_(a), hi_(b)]))
                    if hi_(v) < 1: continue
                    m = iv.mpf(lo_((a + b) / 2)); st2 += [(a, m), (m, b)]
                if ok: continue
                if kb - ka < 1e-6: return False
                km = 0.5 * (ka + kb); stack += [(ka, km), (km, kb)]
        return False if cert else True
    def case2(s, T, cert=False):
        n, M, tau, sM, m0 = s.n, s.M, s.tau, s.sM, s.m0
        Yh = qB(T) * n * s.A
        P = Yh ** 2 / 4 - iv.mpf([max(0, lo_(Yh / 2 - tau)), max(0, hi_(Yh / 2 - tau))]) ** 2
        th = P / (2 * M)
        if cert and lo_(th) >= 1: return True
        if not cert and not hi_(th) < 1: return False
        G = lambda u: sM * u - Yh * u ** 3 / (2 * sM) + u ** 5 / (2 * sM) - Yh / 2 - u * u / 2
        uh2 = iv.mpf([min(lo_(tau), lo_(Yh / 2)), min(hi_(tau), hi_(Yh / 2))])
        if (not cert and hi_(uh2) >= lo_(m0)) or (cert and lo_(uh2) > hi_(m0)):
            ua = iv.mpf(lo_(iv.sqrt(m0))); ub = iv.mpf(hi_(iv.sqrt(uh2)) if not cert else lo_(iv.sqrt(uh2)))
            if cert:
                for i in range(1, 400):
                    u = iv.mpf(lo_(ua + (ub - ua) * i / 400))
                    if hi_(G(u)) < 0: return True
            else:
                stack = [(ua, ub)]; cnt = 0
                while stack:
                    a, b = stack.pop(); cnt += 1
                    if cnt > 200000: return False
                    if lo_(G(iv.mpf([lo_(a), hi_(b)]))) >= 0: continue
                    m = iv.mpf(lo_((a + b) / 2))
                    if hi_(G(m)) < 0: return False
                    stack += [(a, m), (m, b)]
        need = hi_(Yh / 2) >= lo_(tau) if not cert else lo_(Yh / 2) >= hi_(tau)
        if need:
            gt = sM * iv.sqrt(tau) * (1 - th) - Yh / 2 - tau / 2
            if cert and hi_(gt) < 0: return True
            if not cert and not lo_(gt) >= 0: return False
        return False if cert else True
def checkB(n, M0, T):
    s = RowB(n, M0); return s.case1(T) and s.case2(T)
def failB(n, M0, T):
    s = RowB(n, M0); return s.case1(T, cert=True) or s.case2(T, cert=True)

def ceilF(x): return -((-x.numerator) // x.denominator)
if __name__ == '__main__':
    mode = sys.argv[1]; t0 = time.time()
    if mode == 'at':
        n, M = int(sys.argv[2]), int(sys.argv[3]); print(leastT(n, M))
    elif mode == 'sweep':
        c = F(sys.argv[2]); lo, hi = int(sys.argv[3]), int(sys.argv[4]); last = None; used = {}; cur = None
        for n in range(lo, hi + 1):
            M0 = c * n * n
            if cur and checkA(n, M0, cur)[0]: used[cur] += 1; continue
            T = leastT(n, M0)
            if T is None: last = n
            else: cur = T; used[T] = used.get(T, 0) + 1
        print('X6C checker A  c=%s  n in [%d, %d] (M0 = c n^2): last failing n = %s (row holds on [%s, %d]); %.0f s'
              % (c, lo, hi, last, (last + 1) if last else lo, hi, time.time() - t0))
        print('  T used: ' + ', '.join('%s: %d' % kv for kv in sorted(used.items())))
    elif mode == 'fail':
        c = F(sys.argv[2]); n = int(sys.argv[3]); bad = [T for T in TG if not failA(n, c * n * n, T)]
        print('X6C checker A  c=%s n=%d: %d grid points T in 1.10..4.50, not certified failing: %s; %.0f s'
              % (c, n, len(TG), bad or 'none -> certified FAIL at every grid point', time.time() - t0))
    elif mode == 'Bpass':
        c = F(sys.argv[2]); n = int(sys.argv[3]); T = F(sys.argv[4])
        print('X6C checker B c=%s n=%d T=%s: %s; %.1f s' % (c, n, T, 'certified PASS' if checkB(n, c * n * n, T) else 'not certified', time.time() - t0))
    elif mode == 'Bfail':
        c = F(sys.argv[2]); n = int(sys.argv[3]); bad = [str(T) for T in TG if not failB(n, c * n * n, T)]
        print('X6C checker B  c=%s n=%d: grid points not certified failing: %s; %.0f s' % (c, n, bad or 'none -> certified FAIL at every grid point', time.time() - t0))
    elif mode == 'Bsample':
        c = F(sys.argv[2]); lo, hi, cnt, seed = (int(x) for x in sys.argv[3:7]); T = F(sys.argv[7])
        rnd = random.Random(seed); ns = sorted(set([lo, hi] + [int(lo * (hi / lo) ** rnd.random()) for _ in range(cnt)]))
        bad = []; alt = 0
        for n in ns:
            if checkB(n, c * n * n, T): continue
            Ta = leastT(n, c * n * n)
            if Ta is not None and checkB(n, c * n * n, Ta): alt += 1
            else: bad.append(n)
        print('X6C checker B  c=%s: %d values of n in [%d, %d] (log-uniform, seed %d) at T=%s (other T for %d n): not certified %s; %.0f s'
              % (c, len(ns), lo, hi, seed, T, alt, bad or 'none', time.time() - t0))
