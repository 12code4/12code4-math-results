"""Referee 11 (3^2.4.3.4): rigorous enclosures of xi_q(k), sharp integers P*_d, lower-bound integers,
and the arithmetic of the comparison values.  Written from the definitions in paper/draft.tex §3 only.

xi_q(k) = k^(q-1) * sup_{t in (0,1)} ( t * G(lam (1-t)^k) )^(q/2),  G(F) = F/(1+F).
h(t) = t G(lam(1-t)^k) has h'(t) = G(F) * [ (1-t)(1+F) - k t ] / ((1-t)(1+F)), F = lam (1-t)^k,
and r(t) = (1-t)(1+lam(1-t)^k) - k t is strictly decreasing on [0,1] with r(0) = 1+lam > 0 > r(1) = -k,
so h increases up to the unique root t* of r and decreases after it.  If t* is in [a,b] then
h(a) <= sup h = h(t*) <= b * G(lam (1-a)^k).  All evaluations in mpmath interval arithmetic (iv),
200 bits.  Usage: python3 referee11-33434-xi.py
"""
from mpmath import iv, mpf, nstr, floor as mfloor, ceil as mceil
from fractions import Fraction

iv.prec = 200


def I(fr):
    fr = Fraction(fr)
    return iv.mpf(fr.numerator) / fr.denominator


def xi_enclosure(lam, q, k):
    L, Q = I(lam), I(q)
    a, b = mpf(0), mpf(1)
    for _ in range(160):
        m = (a + b) / 2
        T = iv.mpf(m)
        r = (1 - T) * (1 + L * (1 - T) ** k) - k * T
        if r.a > 0:
            a = m
        elif r.b < 0:
            b = m
        else:
            break
    A, B = iv.mpf(a), iv.mpf(b)
    G = lambda F: F / (1 + F)
    lo = (A * G(L * (1 - A) ** k)) ** (Q / 2) * iv.mpf(k) ** (Q - 1)
    hi = (B * G(L * (1 - A) ** k)) ** (Q / 2) * iv.mpf(k) ** (Q - 1)
    return lo.a, hi.b, (a, b)


def table(lam, q, dmax=5):
    xs = [xi_enclosure(lam, q, k) for k in range(1, dmax + 1)]
    two40 = mpf(2) ** 40
    out = []
    for d in range(1, dmax + 1):
        lo = max(x[0] for x in xs[:d])
        hi = max(x[1] for x in xs[:d])
        Pstar = int(mceil(hi * two40))          # sharp upper integer (valid if alpha(d) = max xi)
        Plow = int(mfloor(lo * two40))          # proved lower bound integer: alpha(d) >= xi(k) >= Plow/2^40
        same = (mfloor(lo * two40) == mfloor(hi * two40))
        out.append((d, lo, hi, Pstar, Plow, same))
    return xs, out


def lam_c(mu):
    mu = mpf(mu)
    return mu ** mu / (mu - 1) ** (mu + 1)


if __name__ == "__main__":
    q = Fraction(17, 10)
    for lam in [Fraction(3737, 2000), Fraction(18689, 10000), Fraction(1869, 1000)]:
        xs, out = table(lam, q)
        print(f"lam = {lam} = {float(lam)}, q = {q}")
        for k, (lo, hi, (a, b)) in enumerate(xs, 1):
            print(f"  xi({k}) in [{nstr(mpf(lo), 18)}, {nstr(mpf(hi), 18)}]  width {nstr(mpf(hi - lo), 2)}  t* in [{nstr(mpf(a), 12)}, {nstr(mpf(b), 12)}]")
        for d, lo, hi, Ps, Pl, same in out:
            print(f"  d={d}: max_k<=d xi in [{nstr(mpf(lo), 15)},{nstr(mpf(hi), 15)}]  P*_d = {Ps}  (2^40*hi frac = {nstr(mpf(hi*2**40 - mfloor(hi*2**40)), 4)})"
                  f"  lower int {Pl}  P*-1 provably < 2^40 alpha: {same and Ps == Pl + 1}")
    claimed = [347044366675, 381338745811, 388008978809, 388008978809, 388008978809]
    xs, out = table(Fraction(3737, 2000), q)
    print("claimed P vs proved xi upper bounds (lam = 3737/2000):")
    for (d, lo, hi, Ps, Pl, same), P in zip(out, claimed):
        print(f"  d={d}: P_claimed={P}  P*={Ps}  P-P*={P - Ps}  rel slack {nstr(mpf(P) / (hi * 2**40) - 1, 4)}")
    print("comparison arithmetic: lam_c(mu+1) = mu^mu/(mu-1)^(mu+1)")
    for name, mu in [("Alm upper", "3.451433"), ("lab upper", "3.4370217994"), ("Alm lower", "3.285284"),
                     ("lab lower", "3.352891509"), ("unweighted growth K=19", "2.845909120674")]:
        print(f"  {name}: mu = {mu}: lam_c = {lam_c(mu)}")
