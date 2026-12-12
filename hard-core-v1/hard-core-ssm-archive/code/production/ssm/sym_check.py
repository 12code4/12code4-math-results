"""Computer-assisted replacement of SSSY Lemma 4.1 (symmetrization) for nodes with d children (any d; Z^2 used d <= 3).

Per-node factor (hard-core, message asinh sqrt R, Hoelder exponents (a, q), a = q/(q-1), p = a/2):
    Psi(t) = G(lam * prod(1 - t_i))^(q/2) * (sum_i t_i^p)^(q/a),   G(F) = F/(1+F),   t in [0,1)^d.
alpha_true(d) = sup Psi.  Reduction [proved, journal Entry 3]: with s_i = -log(1 - t_i) and S = sum s_i fixed,
sum g(s_i), g(s) = (1 - e^-s)^p, is maximised by a vector whose positive entries take at most two values
u < v with at most one entry equal to u (g' is unimodal for p > 1; two entries in the strictly convex part
can be spread apart).  So for d <= 3 the sup is the max of
    xi(k)  (k equal entries, k <= d)           -- bounded in xi_bounds.py
    Psi_j(x, y) = G(lam (1-x)^j (1-y))^(q/2) (j x^p + y^p)^(q/a),  j = 1 (d = 2, 3), j = 2 (d = 3).
This script bounds sup Psi_j over [0,1]^2 rigorously (branch and bound; on a box Psi_j <= value at
(lower corner in the G factor, upper corner in the sum factor); mpmath interval arithmetic) and checks
sup Psi_j <= TARGET_d for the given target.
Usage: python3 -I sym_check.py LAM Q TARGET1 [TARGET2 ...] (targets as decimals or fractions)
  TARGETj bounds Psi_j, which is needed for every d >= j + 1; so TARGETj = (bound used for d = j + 1)
  suffices when the bounds are nondecreasing in d.  (Generalised 2026-12-04 to any number of families;
  the reduction holds for every d: positive entries take <= 2 values, at most one at the smaller.)
"""
import sys
from fractions import Fraction as Fr
from mpmath import iv, mpf

iv.prec = 80

def I(fr):
    return iv.mpf([fr.numerator, fr.numerator]) / fr.denominator

def run(lam, q, j, target, minw=Fr(1, 2 ** 22)):
    qI = I(q); aI = qI / (qI - 1); pI = aI / 2; e1 = qI / 2; e2 = qI / aI
    lamI = I(lam); tg = I(target)
    def ub(x0, x1, y0, y1):
        F = lamI * iv.power(1 - I(x0), j) * (1 - I(y0))
        G = F / (1 + F)
        Sm = j * iv.power(I(x1), pI) + iv.power(I(y1), pI) if x1 > 0 or y1 > 0 else iv.mpf(0)
        if x1 == 0 and y1 == 0: return iv.mpf(0)
        return iv.power(G, e1) * iv.power(Sm, e2)
    def val(x, y):
        F = lamI * iv.power(1 - I(x), j) * (1 - I(y)); G = F / (1 + F)
        Sm = j * iv.power(I(x), pI) + iv.power(I(y), pI)
        if x == 0 and y == 0: return iv.mpf(0)
        return iv.power(G, e1) * iv.power(Sm, e2)
    boxes = [(Fr(i, 16), Fr(i + 1, 16), Fr(k, 16), Fr(k + 1, 16)) for i in range(16) for k in range(16)]
    best = mpf(0); nb = 0; maxub = mpf(0)
    while boxes:
        nxt = []
        for (x0, x1, y0, y1) in boxes:
            nb += 1
            u = ub(x0, x1, y0, y1)
            if u.b <= tg.a:
                continue
            c = val((x0 + x1) / 2, (y0 + y1) / 2)
            if c.a > best: best = c.a
            if c.a > tg.b:
                return False, best, nb, "value above target at (%s,%s)" % (float((x0+x1)/2), float((y0+y1)/2))
            if x1 - x0 <= minw:
                return False, best, nb, "box too small, undecided at (%s,%s)" % (float(x0), float(y0))
            xm = (x0 + x1) / 2; ym = (y0 + y1) / 2
            nxt += [(x0, xm, y0, ym), (xm, x1, y0, ym), (x0, xm, ym, y1), (xm, x1, ym, y1)]
        boxes = nxt
    return True, best, nb, "all boxes below target"

if __name__ == "__main__":
    lam = Fr(sys.argv[1]); q = Fr(sys.argv[2]); Ts = [Fr(a) for a in sys.argv[3:]]
    allok = True
    for j, T in enumerate(Ts, start=1):
        ok, best, nb, msg = run(lam, q, j, T)
        allok = allok and ok
        print("j=%d target %.12f: %s; best value found %s; boxes %d; %s" % (j, float(T), "PASS" if ok else "FAIL", iv.nstr(best, 12) if hasattr(iv,'nstr') else best, nb, msg))
    print("ALL PASS" if allok else "SOME FAIL")
