# cntlow: analytic tail of the new counting conditions (note section 6), exact rationals.
# For n >= N_t (every M >= c n^2) the conditions LOC, TRI, S1, Ch, P2 all hold:
#  LOC tail: bins of ratio r, B1 bins for (mu, k) and B2 bins for (mu, (k+2)/2), K values in one bin would give
#   CS(K) >= 2n-1 with t >= t0 = cn/2 - 1 and h = r - 1;  so D <= Dt = 1 + B1(K-1) + C(B2(K-1)+1, 2), and
#   2c n^2 >= (n + Dt + 3/2)^2 kills every k with (k-1)(k+2) > 2M.
#     (T1) r^B1 >= (2/c)(1 + 1/n),  r^B2 >= (1/c)(1 + 1/n)^2         (decreasing right sides)
#     (T2) phi(n) = K^2 t0^2 - (2n-1)(K t0 + K(K-1) + 2 t0 q (r-1)) >= 0  (quadratic, checked: lead > 0, past vertex)
#     (T3) (2c-1) n^2 - 2(Dt+3/2) n - (Dt+3/2)^2 >= 0                     (same)
#  TRI tail: rho2 = (2n-1)(n+3)/(2M) <= (2 + 5/n)/(2c) < 4/3 and (11c/4 - 2) n^2 - 13 n + 7 >= 0 (past vertex).
#  S1, Ch, P2 at M = c n^2:  c^2 n^4 >= 2n(2n-1)^2, c^3 n^6 >= 8n^3(2n-1)^2, c^2 n^4 >= 32 n (2n-1)^2:
#   each is "c^a n^b >= polynomial of lower degree", checked at N_t and with the ratio increasing (both sides
#   divided by the right side's leading term: n^3/(2n-1)^2 etc. increase).
# usage: tail.py c   -> N_t and the parameters
import sys, math
from fractions import Fraction as F
def quad_from(a, b, c0):
    # least integer N >= max(1, vertex) with a N^2 + b N + c0 >= 0 (a > 0)
    assert a > 0
    N = max(1, math.ceil(F(-b, 2 * a)))
    while a * N * N + b * N + c0 < 0: N += 1
    return N
def loc_tail(c):
    best = None
    for r in (F(21, 20), F(11, 10), F(23, 20), F(6, 5), F(5, 4)):
        for K in range(2, 41):
            q = K * K // 4
            # phi(n) with t0 = c n/2 - 1:  K^2 t0^2 - (2n-1)(K t0 + K(K-1) + 2 t0 q (r-1))
            # t0 = alpha n + beta
            al, be = c / 2, F(-1); h = r - 1
            # K^2 (al n + be)^2 = K^2 al^2 n^2 + 2K^2 al be n + K^2 be^2
            # (2n-1)(K(al n+be) + K(K-1) + 2 q h (al n + be)) = (2n-1)(P n + Q), P = K al + 2 q h al, Q = K be + K(K-1) + 2 q h be
            P = K * al + 2 * q * h * al; Q = K * be + K * (K - 1) + 2 * q * h * be
            a2 = K * K * al * al - 2 * P; a1 = 2 * K * K * al * be - (2 * Q - P); a0 = K * K * be * be + Q
            if a2 <= 0: continue
            N2 = quad_from(a2, a1, a0)
            # bins
            B1 = 0
            while r ** B1 < 2 / c: B1 += 1
            B2 = 0
            while r ** B2 < 1 / c: B2 += 1
            # (T1) with these B's needs n large enough: r^B1 >= (2/c)(1+1/n)  <=> n >= (2/c)/(r^B1 - 2/c)
            if r ** B1 == 2 / c or r ** B2 == 1 / c: continue
            N1a = math.ceil((2 / c) / (r ** B1 - 2 / c))
            # (1 + 1/n)^2 <= c r^B2 <=> 1/n <= sqrt(c r^B2) - 1 ; use (1+1/n)^2 <= 1 + 3/n for n >= 1
            N1b = math.ceil(3 / (c * r ** B2 - 1))
            Dt = 1 + B1 * (K - 1) + (B2 * (K - 1) + 1) * (B2 * (K - 1) + 2) // 2
            d = Dt + F(3, 2)
            N3 = quad_from(2 * c - 1, -2 * d, -d * d)
            Nt = max(N1a, N1b, N2, N3)
            if best is None or Nt < best[0]: best = (Nt, r, K, B1, B2, Dt, (N1a, N1b, N2, N3))
    return best
def tri_tail(c):
    # rho2 < 4/3:  (2n-1)(n+3)/(2 c n^2) < 4/3  <= (2 + 5/n)/(2c) < 4/3  <=> 5/n < 8c/3 - 2  (needs c > 3/4)
    assert c > F(3, 4)
    Na = math.floor(5 / (F(8, 3) * c - 2)) + 1
    Nb = quad_from(F(11, 4) * c - 2, F(-13), F(7))
    return max(Na, Nb)
def cheap_tail(c):
    # S1: c^2 n^4 >= 2n(2n-1)^2 <= 8 n^3 ; Ch: c^3 n^6 >= 8 n^3 (2n-1)^2 <= 32 n^5 ; P2: c^2 n^4 >= 32 n(2n-1)^2 <= 128 n^3
    return max(math.ceil(8 / c ** 2), math.ceil(32 / c ** 3), math.ceil(128 / c ** 2))
if __name__ == "__main__":
    c = F(sys.argv[1])
    lt = loc_tail(c); tt = tri_tail(c); ct = cheap_tail(c)
    print('c=%s LOC tail: N=%d (r=%s K=%d B1=%d B2=%d Dt=%d; T1a,T1b,T2,T3 = %s); TRI tail N=%d; S1/Ch/P2 tail N=%d; '
          'N_t = %d' % (c, lt[0], lt[1], lt[2], lt[3], lt[4], lt[5], lt[6], tt, ct, max(lt[0], tt, ct)), flush=True)
