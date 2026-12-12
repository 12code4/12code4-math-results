# hall14 second checker for Prop D3 (written from notes.md §3, not from new11.py): exact Fractions,
# square and cube roots by integer roots with directed rounding; every rounding goes against the claim.
# pass(n,T) certified: both (J7) and (Q) hold with all bounds in the unfavourable direction.
# fail(n,T) certified: (J7) or (Q) fails with all bounds in the favourable direction.
import sys, math
from fractions import Fraction as F
S = 10 ** 40
def icbrt(N):                                   # floor of the real cube root, integer Newton
    if N < 2: return N
    x = 1 << ((N.bit_length() + 2) // 3)
    while True:
        y = (2 * x + N // (x * x)) // 3
        if y >= x: break
        x = y
    while x ** 3 > N: x -= 1
    while (x + 1) ** 3 <= N: x += 1
    return x
def sq_lo(x): x = F(x); return F(math.isqrt(x.numerator * S * S // x.denominator), S)
def sq_hi(x): x = F(x); return F(math.isqrt(-(-x.numerator * S * S // x.denominator)) + 1, S)
def cb_lo(x): x = F(x); return F(icbrt(x.numerator * S ** 3 // x.denominator), S)
def cb_hi(x): x = F(x); return F(icbrt(-(-x.numerator * S ** 3 // x.denominator)) + 1, S)
def terms(n, c, T, fav):
    # fav=False: bounds against the claim (for certifying a pass); fav=True: bounds for it (for certifying a failure)
    M = F(c) * n * n; T = F(T); kmax = n + 1; kmin = M / (2 * n - 1); Lmin = 3 * (M / (2 * n - 1) - 1)
    sig = sq_hi(M / kmax) if fav else sq_lo(M / kmax)          # small sigma is unfavourable
    inv = 1 / sig
    om = cb_lo((1 + inv) / M) if fav else cb_hi((1 + inv) / M)
    s1 = 1 / T + F(2) / (T * T) + kmax * om * om + 5 * om / T + F(6) / (T * T * kmin) \
         + F(kmax, 2 * n) * (1 + inv + F(3) / (T * kmin)) ** 2
    Y = (T * kmax - Lmin) * (1 + inv)
    tau = M / (2 * n)
    Psi = tau * (Y - tau) if Y >= 2 * tau else Y * Y / 4
    th = Psi / (2 * M)
    sqs = sq_hi(sig) if fav else sq_lo(sig)
    sqY = (sq_lo(Y) if fav else sq_hi(Y)) if Y > 0 else F(0)
    lhs = 4 * (Y / sqs + sqY)
    rhs = (1 - th) * F(4, 15) * (sq_hi(M) if fav else sq_lo(M))
    return s1, th, lhs, rhs, Y
def cert_pass(n, c, T):
    s1, th, lhs, rhs, Y = terms(n, c, T, False)
    return s1 < 1 and (Y <= 0 or (th < 1 and lhs <= rhs))
def cert_fail(n, c, T):
    s1, th, lhs, rhs, Y = terms(n, c, T, True)
    return s1 >= 1 or (Y > 0 and (th >= 1 or lhs > rhs))
if __name__ == "__main__":
    import re
    for line in open('d3table.txt'):
        m = re.match(r'D3 c (\S+) n0 (\d+) T\* (\S+)', line)
        if not m: continue
        c, n0, Ts = F(m.group(1)), int(m.group(2)), F(m.group(3))
        grid = [F(300 + i, 100) for i in range(301)]
        p = cert_pass(n0, c, Ts)
        nf = sum(cert_fail(n0 - 1, c, T) for T in grid)
        print('ref11 D3 c', c, 'n0', n0, 'certified pass at (n0,T*):', p, '| n0-1: certified fails', nf, 'of', len(grid), flush=True)
