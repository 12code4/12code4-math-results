"""c5_direct.py -- claims C1 and C5 checked on the DEFINITION of F_d (finite sum), exactly.

For each integer d (default 13..60), s = 1/(2d):
  (a) [exact rationals]  F_d = sum_j c_j W^j q^(-binom(j,2)),  c_j = [z^j](1+qz)(1+2z+qz^2)^(d-1),
      and the inequality   F_d/(W q) <= 2 d e_low (1 - 3s + (53/24)s^2 + 15 s^3),
      where e_low = sum_{k<=40} 1/k! < e is a rational lower bound for e.  This is C5 composed
      with C1 at s = 1/(2d), tested without going through f.
  (b) [exact + arb]  C1 itself:  F_d <= G(W) corr, where G(W), R_2, R_3, R_4 are computed from
      the finite sums sum_j j(j-1)...(j-k+1) c_j W^j (exact rationals) and L = log q is an arb
      ball; also positivity of the c_j.
  (c) [arb]  the closed formula for f used in c4/c3 (refcore.f_ball, non-integer-m formula for
      R_k) agrees with (s/e) G(W) corr/(W q) computed from the finite sums of (b).
Also prints, for information, the same test for d = 2..12 (outside the range of C5).

Run:  python3 c5_direct.py [dmin dmax]        (default 13 60; ~5 s)
"""
import sys
from flint import arb, ctx
from refcore import Q, F_exact, f_ball, upper_q, lower_q

ctx.prec = 256


def e_low(n=40):
    t, tot = Q(1), Q(0)
    for k in range(n + 1):
        tot += t
        t /= (k + 1)
    return tot


def check(d, elow):
    s, W, q, c, F, G = F_exact(d)
    assert all(x > 0 for x in c) and q > 1 and W > 0
    T3 = 1 - 3 * s + Q(53, 24) * s ** 2 + 15 * s ** 3
    lhs = F / (W * q)
    rhs_low = 2 * d * elow * T3
    ok_c5 = lhs <= rhs_low                               # exact rational comparison
    # finite-sum R_k
    S = {2: Q(0), 3: Q(0), 4: Q(0)}
    Wj = Q(1)
    for j, cj in enumerate(c):
        S[2] += j * (j - 1) * cj * Wj
        S[3] += j * (j - 1) * (j - 2) * cj * Wj
        S[4] += j * (j - 1) * (j - 2) * (j - 3) * cj * Wj
        Wj *= W
    R2, R3, R4 = S[2] / G, S[3] / G, S[4] / G            # = W^k G^(k)(W)/G(W)
    L = arb(q).log()
    corr = 1 - L * arb(R2) / 2 + L * L * arb(R4 + 4 * R3 + 2 * R2) / 8
    Gcorr = arb(G) * corr
    ok_c1 = lower_q(Gcorr) >= F                          # certain: lower end of ball >= F
    f_def = arb(s) * Gcorr / (arb.const_e() * arb(W * q))
    f_formula = f_ball(arb(s))
    agree = f_def.overlaps(f_formula) and float((f_def - f_formula).abs_upper()) < 1e-60
    # effective cubic constants
    e = arb.const_e()
    k_true = (arb(lhs) / (2 * d * e) - arb(1 - 3 * s + Q(53, 24) * s ** 2)) / arb(s) ** 3
    k_f = (f_def - arb(1 - 3 * s + Q(53, 24) * s ** 2)) / arb(s) ** 3
    return ok_c5, ok_c1, agree, float(k_true.mid()), float(k_f.mid()), float((Gcorr / arb(F)).mid())


if __name__ == '__main__':
    dmin, dmax = (int(sys.argv[1]), int(sys.argv[2])) if len(sys.argv) > 2 else (13, 60)
    elow = e_low()
    assert arb(elow) < arb.const_e()
    bad = []
    print(' d | C5@def | C1 | f formula = def | (F_d/(Wq)/(2de) - T2)/s^3 | (f - T2)/s^3 | G corr/F_d')
    for d in range(dmin, dmax + 1):
        ok_c5, ok_c1, agree, kt, kf, ratio = check(d, elow)
        if not (ok_c5 and ok_c1 and agree):
            bad.append(d)
        if d <= 16 or d % 10 == 0 or d == dmax or not (ok_c5 and ok_c1 and agree):
            print('%3d | %s | %s | %s | %.6f | %.6f | %.12f' % (d, ok_c5, ok_c1, agree, kt, kf, ratio))
    print('range d = %d..%d: failures: %s' % (dmin, dmax, bad if bad else 'none'))
    if dmin >= 13:
        print('information only, d = 2..12 (outside C5):')
        for d in range(2, 13):
            ok_c5, ok_c1, agree, kt, kf, ratio = check(d, elow)
            print('%3d | %s | %s | %s | %.6f | %.6f | %.12f' % (d, ok_c5, ok_c1, agree, kt, kf, ratio))
