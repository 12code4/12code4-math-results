# Referee's own evaluator of (C1),(C2) of Prop r22:Dprime, written from the paper text.
# Exact rationals; every root r^(1/k) is bracketed by rationals lo<=root<=hi verified by exact k-th powers.
import sys
from fractions import Fraction as F
from decimal import Decimal, getcontext
getcontext().prec = 80
NS = 1000
def root(r, k):
    r = F(r); assert r > 0
    d = Decimal(r.numerator) / Decimal(r.denominator)
    a = d ** (Decimal(1) / Decimal(k))
    eps = Decimal(10) ** -60 * (a if a > 1 else 1)
    lo = F(a - eps); hi = F(a + eps)
    lo = F(lo.numerator * 10**0, lo.denominator)
    assert lo ** k <= r <= hi ** k, (r, k)
    return lo, hi
def pi(q):
    p = F(1)
    for pr in [2, 3, 5, 7][:q]: p *= 1 - F(1, pr)
    return p
def evalrow(q, ex, c, n, T, lam, mode):
    """mode 'up': return (C1 certified true, C2 certified true); mode 'lo': certified false flags."""
    c = F(c); T = F(T); lam = F(lam)
    M = c * n * n; km = n + ex; yo = M / (2 * n - 1); tau = M / (2 * n)
    dq, u, e, P2 = pi(q), 2 ** q, 2 ** q - 1, F(q * (q - 1), 3)
    ts = c * NS / (2 * (NS + ex)); bs = q * c * NS * NS / ((2 * NS - 1) * (NS + ex))
    isig = root(km / M, 2)            # 1/sigma
    m3 = root(M, 3)                   # M^(1/3)
    m6 = root(M, 6)
    up = mode == 'up'
    i_s = isig[1] if up else isig[0]
    X = 1 / (m3[0] if up else m3[1])
    eta = min(i_s, X / (1 - X))
    w1 = root((1 + i_s) / M, 3); w1 = w1[1] if up else w1[0]
    w2 = 1 / ((m3[0] if up else m3[1]) - 1)
    om = min(w1, w2)
    ln = F(km, 2 * n); A0 = 1 + eta; A1 = q / yo
    a0 = km * om ** 2 + ln * A0 ** 2
    a1 = 1 + (2 * q - 1) * om + 2 * ln * A0 * A1 - ts / 2
    a2 = P2 + q * (q - 1) / yo + ln * A1 ** 2 - bs * (bs - ts) / 2
    x = 1 / T
    cand = [a0, a0 + a1 * x + a2 * x * x]
    if a2 < 0:
        v = -a1 / (2 * a2)
        if 0 < v < x: cand.append(a0 + a1 * v + a2 * v * v)
    sup = max(cand)
    C1 = (bs >= F(1, 2)) and sup < 1
    Lmin = q * (yo - 1)
    Yh = (T * km - Lmin) * (1 + eta)
    if Yh <= 0: C2 = True
    else:
        th = (tau * (Yh - tau) if Yh >= 2 * tau else Yh * Yh / 4) / (2 * M)
        kap = dq * (1 - th * (1 - lam)) - th * lam
        U = lam + (1 - lam) * u; b = e + 1 - U / 2
        sY = root(Yh, 2)
        if up:
            lhs = max((e + 1) * sY[1], U / 2 * Yh / m6[0] + b * m6[1]); rhs = kap * root(M, 2)[0]
        else:
            lhs = max((e + 1) * sY[0], U / 2 * Yh / m6[1] + b * m6[0]); rhs = kap * root(M, 2)[1]
        C2 = kap > 0 and lhs <= rhs
    return C1, C2, dict(a0=a0, a1=a1, a2=a2, ts=ts, bs=bs, sup=sup)
# 'up' mode: coefficients rounded so that conditions are harder -> certified pass if both True.
# 'lo' mode: rounded so conditions are easier -> certified fail if not (C1 and C2).
ROWS = [('D3',3,1,'7/10',188716,'291/100'),('D3',3,1,'2/3',258744,'293/100'),('D3',3,1,'13/20',309861,'59/20'),
        ('D3',3,1,'3/5',501650,'149/50'),('D3',3,1,'11/20',826450,'301/100'),('D3k3',3,3,'1/2',1391829,'76/25'),
        ('D4',4,1,'11/20',33043156,'369/100'),('D4k3',4,3,'1/2',63735044,'373/100')]
if __name__ == '__main__':
    full = len(sys.argv) > 1
    for name, q, ex, c, n0, T in ROWS:
        C1, C2, d = evalrow(q, ex, c, n0, T, 0, 'up')
        out = '%s c=%s n0=%d T=%s: pass(C1,C2)=%s,%s  a1>0:%s a2>0:%s bs=%s~%.4f ts~%.4f' % (name, c, n0, T, C1, C2, d['a1']>0, d['a2']>0, d['bs'], float(d['bs']), float(d['ts']))
        big = [evalrow(q, ex, c, m, T, 0, 'up') for m in (n0 + 1, 2 * n0, 10 * n0, 10**4 * n0)]
        out += ' | larger n pass: %s' % all(a and b for a, b, _ in big)
        if full:
            G = [F(i, 100) for i in range(200, (500 if q == 3 else 600) + 1)]
            L = [F(i, 4) for i in range(5)]
            nf = sum(1 for Tg in G for lg in L if all(evalrow(q, ex, c, n0 - 1, Tg, lg, 'lo')[:2]))
            out += ' | grid pts not certified-failing at n0-1: %d of %d' % (nf, len(G) * len(L))
        print(out, flush=True)
