#!/usr/bin/env python3
"""referee6 (2026-12-05): rigorous per-node factors alpha_{lam,q}(d) for the 3.12^2 certificate.

Written from scratch (does not read src/ssm/*.py, psi_arch.py or earlier referees' scripts).

  Psi_d(t) = G(lam prod(1-t_i))^{q/2} (sum t_i^p)^{q-1},  G(F) = F/(1+F),  p = q/(2(q-1)),
  alpha(d) = sup over the closed cube [0,1]^d (Psi_d is continuous there; = sup over [0,1)^d).

Rigour: mpmath interval arithmetic (iv, outward rounding, prec 96 bits unless stated); no Lemma 3.2.
Box bound = min of
  (i)  monotone bound  G(lam prod(1-lo_i))^{q/2} S(hi)^{q-1}  (G increasing, F decreasing, S increasing);
  (ii) mean-value bound for log Psi (needs hi_i < 1 for all i and S > 0 on the box):
       log Psi(t) <= log Psi(c) + sum_i sup_{box} g_i * (t_i - c_i),
       g_i = d log Psi / d t_i = (q/2) [ -1/((1+F)(1-t_i)) + t_i^{p-1}/S ]   (since (q-1) p = q/2),
       evaluated as intervals over the box; c = centre of the box.
Symmetry (default): Psi_d is symmetric, so only boxes meeting t_1 >= ... >= t_d are kept; NOSYM=1 uses the
whole cube.

Modes (lam = LN/LD, q = QN/QD):
  LN LD QN QD xi                 high-precision values 2^40 xi_q(k), k = 1..4, and maximisers (non-rigorous)
  LN LD QN QD alpha1 P           rigorous check alpha(1) <= P/2^40 via the closed form ((s-1)/(s+1))^{q/2},
                                 s = sqrt(1+lam) (proof in the report), at 300-bit intervals
  LN LD QN QD cert D P           full-cube interval branch and bound: Psi_D <= P/2^40 on [0,1]^D
  LN LD QN QD lower D k x P      rigorous point value: Psi_D(x,..,x (k times),0,..) > P/2^40 ? (interval, 300 bits)
  LN LD QN QD sharp D            smallest P with alpha(D) <= P/2^40 candidates: prints floor/ceil of 2^40 alpha(D)
"""
import sys, os
from fractions import Fraction
from mpmath import iv, mp, mpf

LN, LD, QN, QD = map(int, sys.argv[1:5])
MODE = sys.argv[5]
ARGS = sys.argv[6:]
lamF = Fraction(LN, LD); qF = Fraction(QN, QD)
assert 1 < qF < 2
pF = qF / (2 * (qF - 1))        # = a/2, a = q/(q-1)


def setprec(b):
    iv.prec = b
    global LAM, Q2, QM1, P, PM1, ONE
    LAM = iv.mpf(lamF.numerator) / lamF.denominator
    Q2 = iv.mpf(qF.numerator) / (2 * qF.denominator)
    QM1 = iv.mpf((qF - 1).numerator) / (qF - 1).denominator
    P = iv.mpf(pF.numerator) / pF.denominator
    PM1 = iv.mpf((pF - 1).numerator) / (pF - 1).denominator
    ONE = iv.mpf(1)


def pw(x, e):
    """x^e for an interval x >= 0 and an interval e > 0 (monotone in x)."""
    lo = x.a; hi = x.b
    if hi <= 0:
        return iv.mpf(0)
    up = iv.exp(e * iv.log(hi)).b
    if lo <= 0:
        return iv.mpf([0, up])
    return iv.mpf([iv.exp(e * iv.log(lo)).a, up])


def G(F):
    return F / (1 + F)            # note: monotone; for intervals use endpoints explicitly where needed


def Gmono_hi(Flo):
    """upper bound of G on [.., Flo]-type use: G increasing, so G(F) <= G(F.b)."""
    return (Flo / (1 + Flo)).b


def psi_point(t):
    """interval enclosure of Psi_d at a point (list of exact mpf / Fractions given as iv point intervals)."""
    F = LAM
    for ti in t:
        F = F * (1 - ti)
    S = iv.mpf(0)
    for ti in t:
        S = S + pw(ti, P)
    g = F / (1 + F)
    return pw(g, Q2) * pw(S, QM1)


def box_bound(box):
    """rigorous upper bound for Psi_d on the box (list of (lo, hi) mpf pairs)."""
    d = len(box)
    # (i) monotone bound
    Flo_pt = LAM
    for lo, hi in box:
        Flo_pt = Flo_pt * (1 - iv.mpf(lo))      # F at t = lo  (largest F)
    Gmax = (Flo_pt / (1 + Flo_pt))
    Shi = iv.mpf(0)
    for lo, hi in box:
        Shi = Shi + pw(iv.mpf(hi), P)
    ub1 = (pw(iv.mpf(Gmax.b), Q2) * pw(iv.mpf(Shi.b), QM1)).b
    # (ii) mean-value bound on log Psi
    if all(hi < 1 for lo, hi in box) and any(lo > 0 for lo, hi in box):
        T = [iv.mpf([lo, hi]) for lo, hi in box]
        C = [iv.mpf((lo + hi) / 2) for lo, hi in box]        # exact (dyadic) centre
        Fb = LAM
        for ti in T: Fb = Fb * (1 - ti)
        Sb = iv.mpf(0)
        for ti in T: Sb = Sb + pw(ti, P)
        Fc = LAM
        for ci in C: Fc = Fc * (1 - ci)
        Sc = iv.mpf(0)
        for ci in C: Sc = Sc + pw(ci, P)
        logc = Q2 * (iv.log(Fc) - iv.log(1 + Fc)) + QM1 * iv.log(Sc)
        tot = logc
        for ti, ci in zip(T, C):
            g = Q2 * (-1 / ((1 + Fb) * (1 - ti)) + pw(ti, PM1) / Sb)
            tot = tot + g * (ti - ci)
        ub2 = iv.exp(iv.mpf(tot.b)).b
        if ub2 < ub1:
            return ub2
    return ub1


def cert(D, Pint, nosym=False, maxboxes=2_000_000):
    T = iv.mpf(Pint) / (2 ** 40)        # exact (P < 2^53 and power of two)
    Tb = T.a
    stack = [[(mpf(0), mpf(1))] * D]
    nb = 0; best = None; minw = mpf(1)
    while stack:
        box = stack.pop()
        if not nosym:
            if any(box[i][1] < box[i + 1][0] for i in range(D - 1)):
                continue                        # no point with t_1 >= ... >= t_D
        nb += 1
        if nb > maxboxes:
            return False, nb, box, best
        ub = box_bound(box)
        if ub <= Tb:
            continue
        # split the widest side
        k = max(range(D), key=lambda i: box[i][1] - box[i][0])
        lo, hi = box[k]; m = (lo + hi) / 2
        if hi - lo < mpf(2) ** -44:
            return False, nb, box, ub
        if hi - lo < minw: minw = hi - lo
        b1 = list(box); b1[k] = (lo, m); b2 = list(box); b2[k] = (m, hi)
        stack.append(b1); stack.append(b2)
    return True, nb, None, minw


def xi_float(k):
    mp.prec = 200
    lam = mpf(lamF.numerator) / lamF.denominator; q = mpf(qF.numerator) / qF.denominator
    f = lambda t: t * lam * (1 - t) ** k / (1 + lam * (1 - t) ** k)
    # derivative zero: (1-t)(1+lam(1-t)^k) - k t = 0
    g = lambda t: (1 - t) * (1 + lam * (1 - t) ** k) - k * t
    a, b = mpf(0), mpf(1)
    for _ in range(400):
        m = (a + b) / 2
        if g(m) > 0: a = m
        else: b = m
    t = (a + b) / 2
    return mpf(k) ** (q - 1) * f(t) ** (q / 2), t


def main():
    nosym = os.environ.get("NOSYM") == "1"
    if MODE == "xi":
        for k in range(1, 5):
            v, t = xi_float(k)
            print(f"k={k}: 2^40 xi = {mp.nstr(v * 2 ** 40, 20)}  at t = {mp.nstr(t, 20)}")
    elif MODE == "alpha1":
        Pint = int(ARGS[0]); setprec(300)
        s = iv.sqrt(1 + LAM)
        a1 = pw((s - 1) / (s + 1), Q2)
        v = a1 * 2 ** 40
        mp.prec = 120
        print(f"2^40 alpha(1) in [{mp.nstr(mpf(v.a), 25)}, {mp.nstr(mpf(v.b), 25)}]")
        print(f"P_1 = {Pint}: alpha(1) <= P/2^40 is {'PROVED' if v.b <= iv.mpf(Pint) else 'NOT proved'}; "
              f"alpha(1) > P/2^40 is {'PROVED' if v.a > iv.mpf(Pint) else 'not proved'}")
    elif MODE == "cert":
        D, Pint = int(ARGS[0]), int(ARGS[1]); setprec(int(os.environ.get("PREC", "96")))
        import time; t0 = time.time()
        ok, nb, box, info = cert(D, Pint, nosym)
        if ok:
            print(f"cert D={D} P={Pint} ({'whole cube' if nosym else 'sorted region'}): PASS, {nb} boxes, "
                  f"smallest side {mp.nstr(info, 5)}, {time.time() - t0:.1f}s")
        else:
            print(f"cert D={D} P={Pint}: FAIL/undecided after {nb} boxes; box "
                  f"{[(mp.nstr(a, 12), mp.nstr(b, 12)) for a, b in box]} bound {info}")
    elif MODE == "lower":
        D, k, x, Pint = int(ARGS[0]), int(ARGS[1]), ARGS[2], int(ARGS[3]); setprec(300)
        xv = iv.mpf(Fraction(x).numerator) / Fraction(x).denominator   # rational point, enclosed
        t = [xv] * k + [iv.mpf(0)] * (D - k)
        v = psi_point(t) * 2 ** 40; mp.prec = 120
        print(f"Psi_{D} at ({x} x{k}, 0 x{D - k}): 2^40 Psi in [{mp.nstr(mpf(v.a), 22)}, {mp.nstr(mpf(v.b), 22)}]; "
              f"> {Pint}: {'PROVED' if v.a > iv.mpf(Pint) else 'not proved'}")
    elif MODE == "sharp":
        D = int(ARGS[0])
        vals = [xi_float(k)[0] * 2 ** 40 for k in range(1, D + 1)]
        m = max(vals)
        print(f"D={D}: max_k<=D 2^40 xi(k) = {mp.nstr(m, 25)} -> ceil {int(mp.ceil(m))}")


if __name__ == "__main__":
    main()
