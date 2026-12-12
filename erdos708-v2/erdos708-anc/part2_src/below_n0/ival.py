# hall19: certified (interval, exact Fractions) evaluation of the proven sufficient conditions of Theorem 10's
# big-beta types at one integer pair (n, M). Formulas are those of hall18 (notes/hall-thm10-n0-below-1300-...,
# sections 2 and 4) as implemented in the lab's ref18.py, with two changes only:
#   * M is the given integer (ref18 uses M = c n^2); for the D rows Case 1' uses t* = tau/kmax and b* = yVmin/kmax at
#     the actual (n, M) (ref18 freezes them at N*, which is only needed for monotonicity in n);
#   * exact=True replaces the real-form lower bounds by the integer bounds that the proofs actually give:
#       XV6, D2n5: k >= floor(M/(2n-1)) + 1 (k > |S(v)| >= floor(M/v)), L_v >= floor(M/(2n-1)) (D2n5: L_V >= 2 floor),
#       D1: k >= isqrt(M) + 1, L >= isqrt(M);  D2c: k >= floor(2M/(2n-1)) + 1, L >= floor(2M/(2n-1));
#       D2n5 Case 2: y_V >= 2M/(2n-1) instead of M/n.
# Side conditions (Props S1 / Ch / P2 of the GS-demand note) are attached to D1 / D2c / D2n5.
# Returns True / False / None (undecided) as ref18.
import math
from common import R, F
I, AND, lt, le, imax, imin, Psi, quad_lt1, eta_w = R.I, R.AND, R.lt, R.le, R.imax, R.imin, R.Psi, R.quad_lt1, R.eta_w

def side(n, M):
    S1 = M * M >= 2 * n * (2 * n - 1) ** 2
    Ch = M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2
    P2 = Ch and M * M >= 32 * n * (2 * n - 1) ** 2
    return dict(S1=S1, Ch=Ch, P2=P2)

def X6(n, M, T, lam=None, exact=True):
    n = F(n); Mi = I(M); sig, M3, eta, w = eta_w(Mi, I(n))
    A0 = 1 + eta; ts = F(M) / (2 * n * n)
    a0 = n * w * w + A0 * A0 / 2; a1 = 1 - A0 * ts / 2
    c1 = AND(lt(a0, 1), lt(a0 + a1 / F(T), 1))
    tau = Mi / (2 * n); Yh = F(T) * n * (1 + eta); th = Psi(Yh, tau) / (2 * Mi)
    m6 = Mi.root(6)
    lhs = imax(Yh.sqrt(), Yh / m6 / 2 + m6 / 2)
    return AND(c1, lt(th, 1), le(lhs, (1 - th) * Mi.sqrt()))

def XV6(n, M, T, lam, exact=True):
    T = F(T); lam = F(lam); nn = F(n); Mi = I(M); sig, M3, eta, w = eta_w(Mi, I(nn))
    kmin = I(M // (2 * n - 1) + 1) if exact else Mi / (2 * nn - 1)
    A0 = 1 + eta; ts = F(M) / (2 * nn * nn)
    a0 = nn * w * w + A0 * A0 / 2; a1 = 1 + w + A0 / kmin - ts / 2; a2 = 1 / (2 * kmin * kmin)
    c1 = AND(lt(a0, 1), quad_lt1(a0, a1, a2, 1 / T))
    Lmin = kmin - 1
    if Lmin.lo >= nn - 1: return c1
    if not Lmin.hi < nn - 1: return None
    Yh = (T * nn - Lmin) * (1 + eta); tau = Mi / (2 * nn)
    dl = (1 + lam) / 2; rho = lam / dl; U = 2 - lam; b = 1 + lam / 2
    Z = lambda L: (T * nn - L) * (1 + eta) + 2 * rho * (L + 1)
    Zh = imax(Z(Lmin), Z(I(nn - 1)))
    kap = dl * (1 - Psi(Zh, tau) / (2 * Mi))
    if kap.hi <= 0: return False
    m6 = Mi.root(6)
    lhs = imax(2 * Yh.sqrt(), U / 2 * Yh / m6 + b * m6)
    return AND(c1, lt(I(0), kap), le(lhs, kap * Mi.sqrt()))

CF = {'D1': (1, 1, F(1, 2), 2, 1, F(0)), 'D2c': (3, 1, F(1, 2), 2, 1, F(0)), 'D2n5': (3, 2, F(1, 3), 4, 3, F(1, 2))}
def dbase(n, M, nm, exact):
    ex, q, *_ = CF[nm]; nn = F(n); Mi = I(M); kmax = nn + ex
    if nm == 'D1':
        if exact: z = math.isqrt(M); kmin = I(z + 1); Lmin = I(z)
        else: kmin = Mi.sqrt(); Lmin = kmin - 1
        yV = Mi.sqrt(); ylo = yV
    elif nm == 'D2c':
        if exact: z = (2 * M) // (2 * n - 1); kmin = I(z + 1); Lmin = I(z)
        else: kmin = 2 * Mi / (2 * nn - 1); Lmin = kmin - 1
        yV = 2 * Mi / (2 * nn - 1); ylo = yV
    else:
        if exact: z = M // (2 * n - 1); kmin = I(z + 1); Lmin = I(2 * z); ylo = 2 * Mi / (2 * nn - 1)
        else: kmin = Mi / (2 * nn - 1); Lmin = q * (kmin - 1); ylo = Mi / nn
        yV = q * Mi / (2 * nn - 1)
    return nn, Mi, kmax, kmin, Lmin, yV, ylo

def D(nm, n, M, T, lam, exact=True):
    ex, q, delta, u, e, P2 = CF[nm]
    T = F(T); lam = F(lam)
    nn, Mi, kmax, kmin, Lmin, yV, ylo = dbase(n, M, nm, exact)
    sig, M3, eta, w = eta_w(Mi, I(kmax))
    tau = Mi / (2 * nn)
    t1s = tau / kmax; b1s = yV / kmax
    cb = le(I(F(1, 2)), b1s)
    lamn = F(kmax, 2 * nn); A0 = 1 + eta; A1 = q / kmin
    a0 = kmax * w * w + lamn * A0 * A0
    a1 = 1 + (2 * q - 1) * w + 2 * lamn * A0 * A1 - t1s / 2
    a2 = P2 + (1 / kmin if nm == 'D2n5' else 0) + q * (q - 1) / kmin + lamn * A1 * A1 - b1s * (b1s - t1s) / 2
    c1 = AND(cb, lt(a0, 1), quad_lt1(a0, a1, a2, 1 / T))
    Lup = I(kmax - 1) if q == 1 else I(F(4 * kmax, 3))
    if Lmin.lo >= Lup.hi: return c1
    if not Lmin.hi < Lup.lo: return None
    Yh = (T * kmax - Lmin) * (1 + eta)
    if Yh.hi <= 0: return c1
    if Yh.lo <= 0: return None
    dl = lam + (1 - lam) * delta; rho = lam / dl; U = lam + (1 - lam) * u; E = lam * (1 + q) + (1 - lam) * (e + 1)
    b = E - U / 2
    if nm == 'D2n5':
        Z = lambda y: (T * kmax - y + 2) * (1 + eta) + 2 * rho * y
        Zh = imax(Z(ylo), Z(I(F(5, 4) * (kmax + 2))))
    else:
        Z = lambda L: (T * kmax - L) * (1 + eta) + 2 * rho * (L + q)
        Zh = imax(Z(Lmin), Z(Lup))
    kap = dl * (1 - Psi(Zh, tau) / (2 * Mi))
    if kap.hi <= 0: return False
    m6 = Mi.root(6)
    lhs = imax(E * Yh.sqrt(), U / 2 * Yh / m6 + b * m6)
    return AND(c1, lt(I(0), kap), le(lhs, kap * Mi.sqrt()))

SIDE = {'D1': 'S1', 'D2c': 'Ch', 'D2n5': 'P2'}
def cond(typ, n, M, T, lam, exact=True):
    """certified value of type typ's sufficient condition at (n, M, T, lam), side condition included."""
    if typ in SIDE and not side(n, M)[SIDE[typ]]: return False
    if typ == 'X6': return X6(n, M, T, None, exact)
    if typ == 'XV6': return XV6(n, M, T, lam, exact)
    return D(typ, n, M, T, lam, exact)
