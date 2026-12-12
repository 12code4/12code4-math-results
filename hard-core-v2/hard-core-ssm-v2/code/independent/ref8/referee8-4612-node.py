#!/usr/bin/env python3
"""referee8 (2026-12-05): per-node factors alpha(d), d = 1, 2, 3, for the 4.6.12 certificate,
written from draft.tex Section 3 only (no lab code read).  Rigorous interval arithmetic: mpmath.iv
(outward rounding), precision 120 bits.

  Psi_d(t) = G(lam prod(1-t_i))^{q/2} (sum t_i^p)^{q/a},  G(F) = F/(1+F),  a = q/(q-1), p = a/2,
  alpha(d) = sup over the FULL cube [0,1]^d (no two-value reduction, no SSSY Lemma 4).

d = 1: Psi_1(t) = (t G(lam(1-t)))^{q/2}; t G(lam(1-t)) = lam t u/(1+lam u), u = 1-t, has the
unique critical point u* = (sqrt(1+lam)-1)/lam (from lam u^2 + 2u - 1 = 0) and vanishes at t = 0, 1,
so xi(1) = Psi_1(1-u*) exactly; enclosed by evaluating at an interval containing u*.

d = 2, 3: branch and bound on [0,1]^d with three box tests:
  (i)   corner bound  G(lam prod(1-lo_i))^{q/2} (sum hi_i^p)^{q/a}  (monotone factors);
  (ii)  mean-value bound  Psi(c) + sum_i (h_i/2) max|D_i|,  D_i an interval enclosure over the box of
        d Psi/d t_i = (q/2) Psi [ t_i^{p-1}/S - 1/((1+F)(1-t_i)) ]   (S = sum t^p, F = lam prod(1-t));
  (iii) monotonicity collapse: if D_i < 0 on the box, sup = sup on the face t_i = lo_i (> 0: hi_i).
A box whose free coordinates are all but one fixed at 0 is a copy of Psi_1 (since (t^p)^{q/a} =
t^{q/2}), whose sup is xi(1) (exact, above); a box with exactly one free coordinate and others
fixed at 0 is handled that way.  A box with some coordinates fixed at 0 and >= 2 free coordinates
is the lower-dimensional Psi problem embedded (handled by the same code).
Also records rigorous LOWER bounds (point evaluations) to get the sharp integers.

Usage: referee8-4612-node.py LAMNUM LAMDEN QNUM QDEN TARGET_P2 [TARGET_P3]
       (targets are integers P with P/2^40 the claimed bound; default: claimed values)
"""
import sys, time
from fractions import Fraction as Fr
import mpmath
from mpmath import iv, mpf
iv.prec = 120; mpmath.mp.prec = 120

LN, LD, QN, QD = (int(s) for s in sys.argv[1:5]) if len(sys.argv) >= 5 else (613, 100, 703, 500)
lam = iv.mpf(LN) / LD
q = iv.mpf(QN) / QD
qf = Fr(QN, QD)
a_fr = qf / (qf - 1); p_fr = a_fr / 2; qa_fr = qf - 1; q2_fr = qf / 2       # exact rationals
p = iv.mpf(p_fr.numerator) / p_fr.denominator
qa = iv.mpf(qa_fr.numerator) / qa_fr.denominator
q2 = iv.mpf(q2_fr.numerator) / q2_fr.denominator
pm1 = p - 1
TWO40 = iv.mpf(2) ** 40

def ipow(x, e):
    """x^e for interval x >= 0, real e > 0 (monotone)."""
    if x.b <= 0: return iv.mpf(0)
    if x.a <= 0:
        hi = iv.exp(e * iv.log(iv.mpf(x.b)))
        return iv.mpf([0, hi.b])
    return iv.exp(e * iv.log(x))

def G(F): return F / (1 + F)

def psi_pt(t):
    """enclosure of Psi_d at a point t (list of mpf/Fractions given as intervals)."""
    F = lam
    for ti in t: F = F * (1 - ti)
    S = iv.mpf(0)
    for ti in t: S = S + ipow(ti, p)
    return ipow(G(F), q2) * ipow(S, qa)

# ---------------- d = 1 ----------------
def xi1():
    u = (iv.sqrt(1 + lam) - 1) / lam
    t = 1 - u
    val = ipow(t * G(lam * u), q2)
    return val, t

X1, TSTAR = xi1()

# ---------------- branch and bound ----------------
def fr2iv(x):
    return iv.mpf(x.numerator) / x.denominator

def corner(lo, hi):
    F = lam
    for l in lo: F = F * (1 - fr2iv(l))
    S = iv.mpf(0)
    for h in hi: S = S + ipow(fr2iv(h), p)
    return (ipow(G(F), q2) * ipow(S, qa)).b

def corner_lo(lo, hi):
    F = lam
    for h in hi: F = F * (1 - fr2iv(h))
    S = iv.mpf(0)
    for l in lo: S = S + ipow(fr2iv(l), p)
    return (ipow(G(F), q2) * ipow(S, qa)).a

def bnb(d, target, maxboxes=5_000_000, verbose=True, lo0=None, hi0=None):
    """returns (ok, n_boxes, best_lower, best_lower_point)."""
    T = mpf(target)
    best = mpf(0); bestpt = None
    stack = [(lo0 or [Fr(0)] * d, hi0 or [Fr(1)] * d)]
    n = 0; nface1 = 0; ncollapse = 0
    while stack:
        lo, hi = stack.pop(); n += 1
        if n > maxboxes: return False, n, best, bestpt, 'box limit'
        free = [i for i in range(d) if hi[i] > lo[i]]
        fixed_nonzero = [i for i in range(d) if hi[i] == lo[i] and lo[i] != 0]
        # copy of Psi_1: one free coordinate, all others fixed at 0
        if len(free) == 1 and not fixed_nonzero:
            nface1 += 1
            if X1.b <= T: continue
            return False, n, best, bestpt, 'xi(1) above target'
        if len(free) == 0 and not fixed_nonzero:
            continue                                   # origin: Psi = 0
        ub = corner(lo, hi)
        if ub <= T: continue
        # point lower bound at centre
        c = [(lo[i] + hi[i]) / 2 for i in range(d)]
        ci = [fr2iv(x) for x in c]
        pc = psi_pt(ci)
        if pc.a > best: best = pc.a; bestpt = c
        if pc.a > T: return False, n, best, bestpt, 'point above target'
        if all(h < 1 for h in hi) and sum(hi) > 0:
            box = [iv.mpf([fr2iv(lo[i]).a, fr2iv(hi[i]).b]) for i in range(d)]
            F = lam
            for b in box: F = F * (1 - b)
            S = iv.mpf(0)
            for b in box: S = S + ipow(b, p)
            if S.a > 0:
                Psi = iv.mpf([corner_lo(lo, hi), ub])
                D = []
                for i in range(d):
                    D.append(q2 * Psi * (ipow(box[i], pm1) / S - 1 / ((1 + F) * (1 - box[i]))))
                mv = iv.mpf(pc.b)
                for i in free:
                    mv += fr2iv((hi[i] - lo[i]) / 2) * iv.mpf(max(abs(D[i].a), abs(D[i].b)))
                if mv.b <= T: continue
                # monotone collapse
                col = None
                for i in free:
                    if D[i].b < 0: col = (i, 'lo'); break
                    if D[i].a > 0: col = (i, 'hi'); break
                if col is not None:
                    ncollapse += 1
                    i, side = col
                    lo2, hi2 = lo[:], hi[:]
                    if side == 'lo': hi2[i] = lo[i]
                    else: lo2[i] = hi[i]
                    stack.append((lo2, hi2)); continue
        # split widest free coordinate
        i = max(free, key=lambda k: hi[k] - lo[k])
        if hi[i] - lo[i] < Fr(1, 2 ** 60): return False, n, best, bestpt, 'box too small'
        m = (lo[i] + hi[i]) / 2
        lo2, hi2 = lo[:], hi[:]; hi2[i] = m; stack.append((lo2, hi2))
        lo3, hi3 = lo[:], hi[:]; lo3[i] = m; stack.append((lo3, hi3))
    return True, n, best, bestpt, 'face-1 boxes %d, collapses %d' % (nface1, ncollapse)

def xi_k_lower(k):
    """rigorous lower bound for xi(k) from the float critical point (diagonal pattern)."""
    lamf = float(LN) / LD
    a_, b_ = 0.0, 1.0
    for _ in range(200):
        t = (a_ + b_) / 2
        g = (1 - t) * (1 + lamf * (1 - t) ** k) - k * t
        if g > 0: a_ = t
        else: b_ = t
    t = Fr(a_)
    ti = fr2iv(t)
    return psi_pt([ti] * k).a, a_

def selftest():
    """interior sanity test: on [3/10, 4/5]^2 (no faces t_i = 0) the sup is xi(2) on the diagonal;
    the B&B must PASS just above and FAIL just below it."""
    lb, _ = xi_k_lower(2)
    lo0, hi0 = [Fr(3, 10)] * 2, [Fr(4, 5)] * 2
    for eps in (mpf('1e-11'), mpf('-1e-11')):
        ok, n, best, bp, info = bnb(2, mpf(lb) + eps, lo0=lo0[:], hi0=hi0[:])
        print('selftest d=2 on [0.3,0.8]^2, target xi(2)%+.0e: %s (%d boxes, %s)' % (float(eps), 'PASS' if ok else 'FAIL', n, info))
    # d = 3 on [0.3,1]^3: float multistart (L-BFGS-B) gives max 0.5542932558276106 at (0.3, 0.47204, 0.47204),
    # on the face t_1 = 0.3 (exercises the monotone collapse and a 2-dim interior maximum)
    M = mpf('0.5542932558276106')
    lo0, hi0 = [Fr(3, 10)] * 3, [Fr(1)] * 3
    for eps in (mpf('1e-9'), mpf('-1e-9')):
        ok, n, best, bp, info = bnb(3, M + eps, lo0=lo0[:], hi0=hi0[:])
        print('selftest d=3 on [0.3,1]^3, target float-max%+.0e: %s (%d boxes, %s)' % (float(eps), 'PASS' if ok else 'FAIL', n, info))

if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'selftest':
        sys.argv = sys.argv[:1]; selftest(); sys.exit()
    t0 = time.time()
    P = [int(s) for s in sys.argv[5:]] if len(sys.argv) > 5 else [632167603847, 632167603847]
    P1c = 632164070081
    print('lambda = %d/%d, q = %d/%d, p = %s, q/a = %s, q/2 = %s' % (LN, LD, QN, QD, p_fr, qa_fr, q2_fr))
    print('xi(1) enclosure: [%s, %s]   (t* in %s)' % (mpmath.nstr(X1.a, 22), mpmath.nstr(X1.b, 22), mpmath.nstr(TSTAR.mid, 15)))
    x1lo = X1.a * TWO40.a; x1hi = X1.b * TWO40.b
    sharp1 = int(mpmath.ceil(x1hi))
    print('2^40 xi(1) in [%s, %s]; sharp P_1 = %d; sharp-1 < 2^40 xi(1): %s' %
          (mpmath.nstr(x1lo, 20), mpmath.nstr(x1hi, 20), sharp1, (sharp1 - 1) < x1lo))
    assert int(mpmath.floor(x1lo)) == sharp1 - 1, 'enclosure too wide to pin the integer'
    if (LN, LD) == (613, 100):
        print('claimed P_1 = %d >= 2^40 xi(1): %s (slack %d units)' % (P1c, P1c >= x1hi, P1c - sharp1))
    for k in (1, 2, 3):
        lb, tk = xi_k_lower(k)
        print('xi(%d) >= %s (diagonal, t = %.10f), 2^40 * that = %s' % (k, mpmath.nstr(lb, 15), tk, mpmath.nstr(lb * TWO40.a, 15)))
    mode = sys.argv[-1] if False else None
    for d, Pd in zip((2, 3), P):
        T = mpf(Pd) / mpf(2) ** 40
        ok, n, best, bp, info = bnb(d, T)
        print('d=%d target P=%d (%s): %s, boxes %d, best point lower bound %s at %s, %s  [%.0fs]' %
              (d, Pd, mpmath.nstr(T, 15), 'PASS' if ok else 'FAIL', n, mpmath.nstr(best, 15),
               [float(x) for x in bp] if bp else None, info, time.time() - t0))
