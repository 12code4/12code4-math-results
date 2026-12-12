# hall19: float64/numpy mirror of ival.py, vectorised over the T grid; used only to SEARCH (n, M, T, lam).
# Every pass that is reported is re-certified by ival.py (exact intervals).
import math
import numpy as np
TG = np.round(np.arange(101, 801) / 100.0, 2)          # T = 1.01 .. 8.00
LG = [0.0, 0.25, 0.5, 0.75, 1.0]
def side(n, M):
    S1 = M * M >= 2 * n * (2 * n - 1) ** 2
    Ch = M ** 3 >= (2 * n) ** 3 * (2 * n - 1) ** 2
    return dict(S1=S1, Ch=Ch, P2=Ch and M * M >= 32 * n * (2 * n - 1) ** 2)
def ew(M, kmax):
    sig = math.sqrt(M / kmax); M3 = M ** (1 / 3); X = 1 / M3
    return sig, min(1 / sig, X / (1 - X)), min(((1 + 1 / sig) / M) ** (1 / 3), 1 / (M3 - 1))
def Psi(Z, tau): return np.where(Z >= 2 * tau, tau * (Z - tau), Z * Z / 4)
def qmax(a0, a1, a2, x):
    v1 = a0 + a1 * x + a2 * x * x; best = np.maximum(a0, v1)
    if a2 < 0:
        xv = -a1 / (2 * a2); inside = (xv > 0) & (xv < x)
        best = np.where(inside, np.maximum(best, a0 + a1 * xv + a2 * xv * xv), best)
    return best
def X6(n, M, lam=None, exact=True):
    sig, eta, w = ew(M, n); A0 = 1 + eta; ts = M / (2 * n * n)
    a0 = n * w * w + A0 * A0 / 2; a1 = 1 - A0 * ts / 2
    c1 = (a0 < 1) & (a0 + a1 / TG < 1)
    tau = M / (2 * n); Yh = TG * n * (1 + eta); th = Psi(Yh, tau) / (2 * M); m6 = M ** (1 / 6)
    lhs = np.maximum(np.sqrt(Yh), Yh / m6 / 2 + m6 / 2)
    return c1 & (th < 1) & (lhs <= (1 - th) * math.sqrt(M))
def XV6(n, M, lam, exact=True):
    sig, eta, w = ew(M, n)
    kmin = (M // (2 * n - 1) + 1) if exact else M / (2 * n - 1)
    A0 = 1 + eta; ts = M / (2 * n * n)
    a0 = n * w * w + A0 * A0 / 2; a1 = 1 + w + A0 / kmin - ts / 2; a2 = 1 / (2 * kmin * kmin)
    c1 = (a0 < 1) & (qmax(a0, a1, a2, 1 / TG) < 1)
    Lmin = kmin - 1
    if Lmin >= n - 1: return c1
    Yh = (TG * n - Lmin) * (1 + eta); tau = M / (2 * n)
    dl = (1 + lam) / 2; rho = lam / dl; U = 2 - lam; b = 1 + lam / 2
    Z = lambda L: (TG * n - L) * (1 + eta) + 2 * rho * (L + 1)
    Zh = np.maximum(Z(Lmin), Z(n - 1))
    kap = dl * (1 - Psi(Zh, tau) / (2 * M)); m6 = M ** (1 / 6)
    lhs = np.maximum(2 * np.sqrt(Yh), U / 2 * Yh / m6 + b * m6)
    return c1 & (kap > 0) & (lhs <= kap * math.sqrt(M))
CF = {'D1': (1, 1, 0.5, 2, 1, 0.0), 'D2c': (3, 1, 0.5, 2, 1, 0.0), 'D2n5': (3, 2, 1 / 3, 4, 3, 0.5)}
def D(nm, n, M, lam, exact=True):
    ex, q, delta, u, e, P2 = CF[nm]; kmax = n + ex
    if nm == 'D1':
        if exact: z = math.isqrt(M); kmin = z + 1; Lmin = z
        else: kmin = math.sqrt(M); Lmin = kmin - 1
        yV = math.sqrt(M); ylo = yV
    elif nm == 'D2c':
        if exact: z = (2 * M) // (2 * n - 1); kmin = z + 1; Lmin = z
        else: kmin = 2 * M / (2 * n - 1); Lmin = kmin - 1
        yV = 2 * M / (2 * n - 1); ylo = yV
    else:
        if exact: z = M // (2 * n - 1); kmin = z + 1; Lmin = 2 * z; ylo = 2 * M / (2 * n - 1)
        else: kmin = M / (2 * n - 1); Lmin = 2 * (kmin - 1); ylo = M / n
        yV = 2 * M / (2 * n - 1)
    sig, eta, w = ew(M, kmax); tau = M / (2 * n)
    t1s = tau / kmax; b1s = yV / kmax
    lamn = kmax / (2 * n); A0 = 1 + eta; A1 = q / kmin
    a0 = kmax * w * w + lamn * A0 * A0
    a1 = 1 + (2 * q - 1) * w + 2 * lamn * A0 * A1 - t1s / 2
    a2 = P2 + (1 / kmin if nm == 'D2n5' else 0) + q * (q - 1) / kmin + lamn * A1 * A1 - b1s * (b1s - t1s) / 2
    c1 = (b1s >= 0.5) & (a0 < 1) & (qmax(a0, a1, a2, 1 / TG) < 1)
    Lup = kmax - 1 if q == 1 else 4 * kmax / 3
    if Lmin >= Lup: return c1 & np.ones_like(TG, dtype=bool)
    Yh = (TG * kmax - Lmin) * (1 + eta)
    dl = lam + (1 - lam) * delta; rho = lam / dl; U = lam + (1 - lam) * u; E = lam * (1 + q) + (1 - lam) * (e + 1)
    b = E - U / 2
    if nm == 'D2n5':
        Z = lambda y: (TG * kmax - y + 2) * (1 + eta) + 2 * rho * y
        Zh = np.maximum(Z(ylo), Z(1.25 * (kmax + 2)))
    else:
        Z = lambda L: (TG * kmax - L) * (1 + eta) + 2 * rho * (L + q)
        Zh = np.maximum(Z(Lmin), Z(Lup))
    kap = dl * (1 - Psi(Zh, tau) / (2 * M)); m6 = M ** (1 / 6)
    lhs = np.maximum(E * np.sqrt(np.maximum(Yh, 0)), U / 2 * Yh / m6 + b * m6)
    c2 = (kap > 0) & (lhs <= kap * math.sqrt(M))
    return c1 & np.where(Yh <= 0, True, c2)
SIDE = {'D1': 'S1', 'D2c': 'Ch', 'D2n5': 'P2'}
TYPES = ['X6', 'XV6', 'D1', 'D2c', 'D2n5']
def find(typ, n, M, exact=True):
    """some (T, lam) where the float condition holds, or None."""
    if typ in SIDE and not side(n, M)[SIDE[typ]]: return None
    lams = [None] if typ == 'X6' else LG
    for lam in lams:
        if typ == 'X6': ok = X6(n, M)
        elif typ == 'XV6': ok = XV6(n, M, lam, exact)
        else: ok = D(typ, n, M, lam, exact)
        idx = np.nonzero(ok)[0]
        if len(idx): return (float(TG[idx[len(idx) // 2]]), lam)
    return None
