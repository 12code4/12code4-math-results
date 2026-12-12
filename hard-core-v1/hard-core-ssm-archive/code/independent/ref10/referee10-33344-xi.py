#!/usr/bin/env python3
"""referee10 (2026-12-05): rigorous enclosures of xi_q(k), k = 1..D, by mpmath interval arithmetic.

xi_q(k) = k^(q-1) * sup_{t in (0,1)} h(t)^(q/2),  h(t) = t * G(lam (1-t)^k),  G(F) = F/(1+F).
d/dt log h = 1/t - k/((1-t)(1+F)), so the critical points are the roots of
phi(t) = (1-t)(1+lam(1-t)^k) - k t, which is strictly decreasing from 1+lam > 0 to -k < 0: one root
t*, h increases on (0,t*) and decreases on (t*,1).  We bracket t* in [a,b] by interval bisection
(sign of phi checked in interval arithmetic), then
   upper:  sup h <= b * G(lam (1-a)^k)          (t <= b, F >= lam(1-b)^k ... monotone pieces)
   lower:  h(m) at a rational m in [a,b], lower end of its interval.
Prints, for each d, alpha(d) = max_{k<=d} xi(k) enclosures [literature: SSSY Lemma 4; paper Lemma 3.2]
and the sharp integer P_d = ceil(2^40 * upper) with a proof that P_d - 1 < 2^40 * lower, i.e. one unit
less is NOT an upper bound (lower bound of xi exceeds (P_d-1)/2^40).
Usage: referee10-33344-xi.py LAMNUM LAMDEN QNUM QDEN D
"""
import sys
from mpmath import iv, mp, mpf
from fractions import Fraction
iv.prec = 200; mp.prec = 200
def LO(x): return mp.mpf(x._mpi_[0])
def HI(x): return mp.mpf(x._mpi_[1])
ln, ld, qn, qd, D = map(int, sys.argv[1:6])
lam = iv.mpf(ln) / ld; q = iv.mpf(qn) / qd
def phi(t, k): return (1 - t) * (1 + lam * (1 - t) ** k) - k * t
def G(F): return F / (1 + F)
TWO40 = iv.mpf(2) ** 40
res = {}
for k in range(1, D + 1):
    a, b = Fraction(0), Fraction(1)
    for _ in range(170):
        m = (a + b) / 2
        v = phi(iv.mpf(m.numerator) / m.denominator, k)
        if LO(v) > 0: a = m
        elif HI(v) < 0: b = m
        else: break
    A = iv.mpf(a.numerator) / a.denominator; B = iv.mpf(b.numerator) / b.denominator
    assert LO(phi(A, k)) > 0 and HI(phi(B, k)) < 0
    hup = B * G(lam * (1 - A) ** k)                       # interval; take .b
    m = (a + b) / 2; M = iv.mpf(m.numerator) / m.denominator
    hlo = M * G(lam * (1 - M) ** k)
    kk = iv.mpf(k) ** (q - 1)
    up = HI(kk * iv.mpf(HI(hup)) ** (q / 2))
    lo = LO(kk * iv.mpf(LO(hlo)) ** (q / 2))
    res[k] = (lo, up, m)
    print("k=%d t* in [%s, %s]  xi in [%s, %s]  width %.2e" % (k, mp.nstr(LO(A), 20), mp.nstr(HI(B), 20),
          mp.nstr(lo, 25), mp.nstr(up, 25), float(up - lo)))
print("alpha(d) = max_{k<=d} xi(k):")
for d in range(1, D + 1):
    kb = max(range(1, d + 1), key=lambda k: res[k][1])
    lo, up = res[kb][0], max(res[k][1] for k in range(1, d + 1))
    P = int(mp.ceil(up * 2 ** 40))
    sharp = HI(iv.mpf(P - 1) / TWO40) < lo      # (P-1)/2^40 < xi(kb) lower bound
    print("d=%d argmax k=%d  2^40*alpha in [%s, %s]  sharp P_%d = %d  (P-1 fails: %s)  ratio to max: %s" % (
        d, kb, mp.nstr(lo * 2 ** 40, 18), mp.nstr(up * 2 ** 40, 18), d, P, sharp,
        " ".join("xi(%d)/xi(%d)=%.6f" % (k, kb, float(res[k][1] / res[kb][0])) for k in range(1, d + 1))))
