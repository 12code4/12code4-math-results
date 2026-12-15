#!/usr/bin/env python3
"""Rigorous upper bound for the per-node factor of the weighted criterion, general rational q.
(Independent checker, 2026-12-04; generalises psi_bb_iv.py to any lam, q and to the 2-D families
of Lemma 2.1'.)

  mode j = 0 : sup_{t in [0,1]}   Psi_1(t) = G(lam(1-t))^{q/2} * t^{p(q-1)}        (= xi_q(1))
  mode j >= 1: sup_{[0,1]^2} Psi^(j)(x,y) = G(lam(1-x)^j(1-y))^{q/2} * (j x^p + y^p)^{q-1}
  with G(F) = F/(1+F), a = q/(q-1), p = a/2 (so q/a = q-1).
  mode full d (written 'full2', 'full3'): sup over [0,1]^d of Psi_d directly (no reduction lemma),
  using permutation symmetry only (boxes not meeting t1 >= ... >= td are discarded).

Box bound: the G-part is nonincreasing in every coordinate, the sum-part nondecreasing, so on a
box [l,u] the function is <= A(l)*B(u).  Everything (lam, exponents, powers) is an mpmath interval
(iv, 60 bits), the box corners are exact dyadic numbers, and the test is (upper end) <= T = P/2^40.
Usage: python3 psi_j_iv.py MODE lam_num lam_den q_num q_den P"""
import sys, time
from mpmath import iv, mpf
iv.prec = 60

def main():
    mode = sys.argv[1]
    ln, ld, qn, qd, P = (int(a) for a in sys.argv[2:7])
    lam = iv.mpf(ln) / ld
    q = iv.mpf(qn) / qd
    eq2, eq1 = q / 2, q - 1
    ep = (q / (q - 1)) / 2          # p
    T = mpf(P) / 2 ** 40
    def pw(x, e):                   # x >= 0 exact dyadic, interval power
        return iv.mpf(0) if x == 0 else iv.mpf(x) ** e
    if mode.startswith('full'):
        d = int(mode[4:]); wts = None
    elif int(mode) == 0:
        d = 1
    else:
        d = 2; j = int(mode)
    def ub(l, u):
        if mode.startswith('full'):
            pr = iv.mpf(1)
            for x in l: pr = pr * (1 - iv.mpf(x))
            s = iv.mpf(0)
            for x in u: s = s + pw(x, ep)
        elif d == 1:
            pr = 1 - iv.mpf(l[0]); s = pw(u[0], ep)
        else:
            pr = (1 - iv.mpf(l[0])) ** j * (1 - iv.mpf(l[1]))
            s = j * pw(u[0], ep) + pw(u[1], ep)
        F = lam * pr
        A = (F / (1 + F)) ** eq2 if F.b > 0 else iv.mpf(0)
        B = s ** eq1 if s.b > 0 else iv.mpf(0)
        return (A * B).b
    def val(c):                     # float value at a point, diagnostics only
        import math
        qq = qn / qd; pp = qq / (qq - 1) / 2; lf = ln / ld
        if mode.startswith('full'):
            pr = 1; s = 0
            for x in c: pr *= 1 - x; s += x ** pp
        elif d == 1: pr = 1 - c[0]; s = c[0] ** pp
        else: pr = (1 - c[0]) ** j * (1 - c[1]); s = j * c[0] ** pp + c[1] ** pp
        F = lf * pr
        return (F / (1 + F)) ** (qq / 2) * s ** (qq - 1)
    t0 = time.time()
    stack = [(tuple([mpf(0)] * d), tuple([mpf(1)] * d))]
    nb = ncert = 0; best = 0; bestc = None
    while stack:
        l, u = stack.pop(); nb += 1
        if mode.startswith('full') and any(l[i + 1] > u[i] for i in range(d - 1)):
            continue
        c = [float((l[i] + u[i]) / 2) for i in range(d)]
        v = val(c)
        if v > best: best, bestc = v, c
        if ub(l, u) <= T:
            ncert += 1; continue
        k = max(range(d), key=lambda i: u[i] - l[i])
        if u[k] - l[k] < mpf(2) ** -50:
            print("FAIL at box", l, u); return 1
        m = (l[k] + u[k]) / 2
        u1 = list(u); u1[k] = m; l2 = list(l); l2[k] = m
        stack.append((l, tuple(u1))); stack.append((tuple(l2), u))
    print(f"mode={mode} lam={ln}/{ld} q={qn}/{qd} P={P} T={float(T):.12f}: PASS, boxes={nb}, certified={ncert}, "
          f"best point {best:.12f} at {['%.6f' % x for x in bestc]}, rel.gap {(float(T)-best)/float(T):.2e}, {time.time()-t0:.0f}s")
    return 0

if __name__ == "__main__":
    sys.exit(main())
