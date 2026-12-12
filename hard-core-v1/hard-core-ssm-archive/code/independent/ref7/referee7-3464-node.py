#!/usr/bin/env python3
"""referee7 (3.4.6.4): rigorous per-node factors alpha_{lambda,q}(d) for q = 8/5.

Written from paper/draft.tex Sec. 3 only.  With q = 8/5: a = 8/3, p = 4/3, q/2 = 4/5, q/a = 3/5, and
with t_i = u_i^3 (a bijection of [0,1]),
    Psi_d(t)^5 = Phi_d(u) = G(F)^4 (sum u_i^4)^3,   F = lam * prod (1 - u_i^3),   G(F) = F/(1+F),
a rational function, smooth on the closed cube.  So alpha(d) <= T  <=>  max_{[0,1]^d} Phi_d <= T^5.

Rigorous part: mpmath interval arithmetic (mpmath.iv, outward rounding), branch and bound on the
whole closed cube [0,1]^d (or on the sorted region u_1 >= ... >= u_d, Phi being symmetric; NOSYM=1
forces the whole cube).  Upper bound on a box = min of
  (1) monotone bound  G(lam prod(1-lo^3))^4 (sum hi^4)^3,
  (2) mean-value form Phi(c) + sum_i dPhi/du_i(box) * (box_i - c_i), with
      dPhi/du_i = -12 u_i^2 S^3 G^3 lam prod_{j!=i}(1-u_j^3)/(1+F)^2 + 12 u_i^3 S^2 G^4  (S = sum u^4).
No use of Lemma 3.2 (two-value reduction) or of [SSSY, Lemma 4].

Usage:
  referee7-3464-node.py LN LD xi                      float values 2^40 xi(k), k = 1..5 (heuristic)
  referee7-3464-node.py LN LD alpha1 P                 closed form alpha(1) = ((s-1)/(s+1))^{4/5} <= P/2^40 ?
  referee7-3464-node.py LN LD cert D P                 B&B: alpha(D) <= P/2^40 ?  (prints PASS/FAIL, boxes)
  referee7-3464-node.py LN LD lower D k x P            interval point value at (x,..,x [k times],0,..): > P/2^40 ?
  referee7-3464-node.py LN LD fam j P                  B&B for the Lemma 3.2 family Psi^(j)(x,y) on [0,1]^2
lambda = LN/LD (q is fixed at 8/5).
"""
import sys, os, time
from fractions import Fraction as Fr
from mpmath import iv, mp, mpf
import mpmath

iv.prec = int(os.environ.get('PREC', '96'))
mp.prec = 300


def I(x):
    if isinstance(x, Fr):
        return iv.mpf(x.numerator) / iv.mpf(x.denominator)
    return iv.mpf(x)


class Phi:
    def __init__(self, lam, mult=None):
        self.lam = I(lam)
        self.mult = mult   # multiplicities for Lemma 3.2 families (variables x,y with weights j,1)

    def parts(self, U):
        lam = self.lam
        m = self.mult or [1] * len(U)
        one = iv.mpf(1)
        cub = [u * u * u for u in U]
        prod = one
        for c, k in zip(cub, m):
            prod = prod * (one - c) ** k
        F = lam * prod
        G = F / (one + F)
        S = iv.mpf(0)
        for u, k in zip(U, m):
            S = S + k * u ** 4
        return cub, F, G, S, m

    def val(self, U):
        cub, F, G, S, m = self.parts(U)
        return G ** 4 * S ** 3

    def grad(self, U):
        cub, F, G, S, m = self.parts(U)
        one = iv.mpf(1)
        out = []
        for i, u in enumerate(U):
            pr = self.lam
            for j, (c, k) in enumerate(zip(cub, m)):
                kk = k - 1 if j == i else k
                if kk:
                    pr = pr * (one - c) ** kk
            mi = m[i]
            g = mi * (-12 * u * u * S ** 3 * G ** 3 * pr / (one + F) ** 2 + 12 * u ** 3 * S ** 2 * G ** 4)
            out.append(g)
        return out

    def mono(self, lo, hi):
        one = iv.mpf(1)
        m = self.mult or [1] * len(lo)
        prod = one
        for l, k in zip(lo, m):
            prod = prod * (one - I(l) ** 3) ** k
        F = self.lam * prod
        G = F / (one + F)
        S = iv.mpf(0)
        for h, k in zip(hi, m):
            S = S + k * I(h) ** 4
        return (G ** 4 * S ** 3).b

    def upper(self, lo, hi):
        b1 = self.mono(lo, hi)
        box = [iv.mpf([I(l).a, I(h).b]) for l, h in zip(lo, hi)]
        c = [(l + h) / 2 for l, h in zip(lo, hi)]
        pc = self.val([I(x) for x in c])
        gr = self.grad(box)
        tot = pc
        for g, l, h, cc in zip(gr, lo, hi, c):
            tot = tot + g * (iv.mpf([I(l).a, I(h).b]) - I(cc))
        return min(b1, tot.b), pc


def bnb(lam, d, P, sym=True, mult=None, maxbox=5_000_000):
    """Prove max Phi <= (P/2^40)^5 on [0,1]^d (sorted region if sym).  Returns (ok, boxes, witness)."""
    T5 = (I(Fr(P, 2 ** 40)) ** 5).a           # lower end of the target: conservative
    f = Phi(lam, mult)
    stack = [([Fr(0)] * d, [Fr(1)] * d)]
    nbox = 0
    best = None
    while stack:
        lo, hi = stack.pop()
        if sym and any(hi[i] < lo[i + 1] for i in range(d - 1)):
            continue                          # box disjoint from u_1 >= u_2 >= ... >= u_d
        nbox += 1
        if nbox > maxbox:
            return False, nbox, ('maxbox', lo, hi)
        ub, pc = f.upper(lo, hi)
        if best is None or pc.a > best[0]:
            best = (pc.a, [(l + h) / 2 for l, h in zip(lo, hi)])
        if ub <= T5:
            continue
        if pc.a > T5:
            return False, nbox, ('point exceeds', [(l + h) / 2 for l, h in zip(lo, hi)], pc)
        k = max(range(d), key=lambda i: hi[i] - lo[i])
        if hi[k] - lo[k] < Fr(1, 2 ** 46):
            return False, nbox, ('tiny box', lo, hi, ub)
        mid = (lo[k] + hi[k]) / 2
        l2 = list(lo); h2 = list(hi)
        h2[k] = mid; l2[k] = mid
        stack.append((lo, h2)); stack.append((l2, hi))
    return True, nbox, best


def xi_float(lam, k):
    """2^40 xi(k), float (mp, 300 bits), maximising Phi on the diagonal: heuristic."""
    lam = mpf(lam.numerator) / lam.denominator
    def phi(u):
        F = lam * (1 - u ** 3) ** k
        return (F / (1 + F)) ** 4 * (k * u ** 4) ** 3
    # d/dt log(t G(lam (1-t)^k)) = 0  <=>  (1-t)(1 + lam (1-t)^k) - k t = 0  (decreasing in t)
    lo, hi = mpf(0), mpf(1)
    for _ in range(400):
        t = (lo + hi) / 2
        if (1 - t) * (1 + lam * (1 - t) ** k) - k * t > 0:
            lo = t
        else:
            hi = t
    u = mpmath.cbrt((lo + hi) / 2)
    return phi(u) ** (mpf(1) / 5) * 2 ** 40, u


def main():
    a = sys.argv
    lam = Fr(int(a[1]), int(a[2]))
    mode = a[3]
    sym = os.environ.get('NOSYM') != '1'
    if mode == 'xi':
        for k in range(1, 6):
            v, u = xi_float(lam, k)
            print(f'k={k}  2^40 xi = {mpmath.nstr(v, 20)}  at u = {mpmath.nstr(u, 15)} (t = {mpmath.nstr(u**3, 12)})')
    elif mode == 'alpha1':
        P = int(a[4])
        iv.prec = 300
        L = I(lam)
        s = iv.sqrt(1 + L)
        A = (s - 1) / (s + 1)              # = max_t t G(lam (1-t))
        al = A ** (iv.mpf(4) / 5) * 2 ** 40
        print(f'2^40 alpha(1) in {al}')
        T = I(Fr(P, 2 ** 40))
        if (A ** 4).b <= (T ** 5).a:
            print(f'alpha1 PASS: alpha(1) <= {P}/2^40  [interval, 300 bits]')
        elif (A ** 4).a > (T ** 5).b:
            print(f'alpha1 TOO SMALL: alpha(1) > {P}/2^40  [interval, 300 bits]')
        else:
            print('alpha1 undecided')
    elif mode == 'cert':
        d = int(a[4]); P = int(a[5])
        t0 = time.time()
        ok, nb, info = bnb(lam, d, P, sym=sym)
        print(f'cert d={d} P={P} sym={sym}: {"PASS" if ok else "FAIL"} boxes={nb} time={time.time()-t0:.1f}s info={info if not ok else ""}')
        if ok:
            print(f'   best centre value 2^40 Phi^(1/5) ~ {float(info[0]) ** 0.2 * 2**40:.3f} at {[float(x) for x in info[1]]}')
    elif mode == 'fam':
        j = int(a[4]); P = int(a[5])
        t0 = time.time()
        ok, nb, info = bnb(lam, 2, P, sym=False, mult=[j, 1])
        print(f'fam j={j} P={P}: {"PASS" if ok else "FAIL"} boxes={nb} time={time.time()-t0:.1f}s')
    elif mode == 'lower':
        d = int(a[4]); k = int(a[5]); x = Fr(a[6]); P = int(a[7])
        iv.prec = 300
        U = [I(x)] * k + [I(0)] * (d - k)
        v = Phi(lam).val(U)
        T = I(Fr(P, 2 ** 40))
        print(f'lower d={d} point ({x}) x{k}: 2^40 Phi^(1/5) in {v ** (iv.mpf(1)/5) * 2**40}')
        if v.a > (T ** 5).b:
            print(f'lower PROVED: alpha({d}) > {P}/2^40  [interval point value, 300 bits]')
        else:
            print('lower NOT proved')
    else:
        print(__doc__)


if __name__ == '__main__':
    main()
