#!/usr/bin/env python3
"""Referee's own rigorous per-node bounds (written from draft.tex Sec. 3 only).

alpha(1) = xi_q(1) = ((r-1)/(r+1))^{q/2}, r = sqrt(1+lam)  (closed form, checked exactly in integers)
alpha(d) = max_{1<=j<=d-1} sup_{[0,1]^2} Psi^(j)  (Lemma two-value), Psi^(j) = G(lam(1-x)^j(1-y))^{q/2} (j x^p + y^p)^{q-1}.
Each sup is bounded by branch and bound in mpmath interval arithmetic, using on every box the
minimum of (i) the monotone corner bound and (ii) a corner-centred mean-value bound on log Psi
with an interval enclosure of the gradient (second order near interior maxima).

Usage: node_iv.py lam_num lam_den q_num q_den P_1 ... P_5   -> proves alpha(d) <= P_d/2^40, d=1..5
       node_iv.py cand lam_num lam_den q_num q_den delta     -> prints ceil(2^40 max_{k<=d} xi(k) (1+delta))
"""
import sys, time
from fractions import Fraction as Fr
from math import isqrt
from mpmath import iv, mp, mpf

def xi_hp(lam, q, k):
    # high precision xi_q(k): maximise h(t) = t*lam(1-t)^k/(1+lam(1-t)^k) by golden section (float diag)
    mp.dps = 50
    lam = mpf(lam.numerator) / lam.denominator; q = mpf(q.numerator) / q.denominator
    h = lambda t: t * lam * (1 - t) ** k / (1 + lam * (1 - t) ** k)
    a, b = mpf(0), mpf(1); g = (mp.sqrt(5) - 1) / 2
    c, d = b - g * (b - a), a + g * (b - a); fc, fd = h(c), h(d)
    for _ in range(300):
        if fc > fd: b, d, fd = d, c, fc; c = b - g * (b - a); fc = h(c)
        else: a, c, fc = c, d, fd; d = a + g * (b - a); fd = h(d)
    return mpf(k) ** (q - 1) * max(fc, fd) ** (q / 2)

def prove_mode0(lam, q, P):
    # alpha(1) = ((r-1)/(r+1))^{q/2}; with lam = n/m: (r-1)/(r+1) = (r-1)^2/lam = (1+lam+1-2r)/lam = (2+lam-2r)/lam
    # need (P/2^40)^{2/q} >= (2+lam-2r)/lam, i.e. (P/2^40)^{2 qd} >= ((2+lam-2r)/lam)^{qn}  (q = qn/qd)
    # r = sqrt(1+lam) >= r_lo rational => RHS <= ((2+lam-2 r_lo)/lam)^{qn}
    n1 = (lam + 1).numerator; d1 = (lam + 1).denominator
    S = 10 ** 60
    r_lo = Fr(isqrt(n1 * d1 * S * S), d1 * S)   # floor(sqrt(n1/d1) * S)/S <= r
    assert r_lo * r_lo <= lam + 1
    base = (2 + lam - 2 * r_lo) / lam
    lhs = Fr(P, 2 ** 40) ** (2 * q.denominator)
    rhs = base ** q.numerator
    ok = lhs >= rhs
    print(f"  mode 0 (alpha(1), exact integer check of closed form) vs P_1={P}: {'PASS' if ok else 'FAIL'}"
          f"  alpha(1)~{float(base)**(float(q)/2):.12f} T={P/2**40:.12f}")
    return ok

def prove_mode_j(lam_f, q_f, j, P, prec=90):
    iv.prec = prec
    lam = iv.mpf(lam_f.numerator) / lam_f.denominator
    q = iv.mpf(q_f.numerator) / q_f.denominator
    e2 = q / 2; e1 = q - 1; p = q / (2 * (q - 1)); pm1 = p - 1
    T = iv.mpf(P) / 2 ** 40; logT = iv.log(T)
    one = iv.mpf(1); zero = iv.mpf(0)
    def pw(x, e):  # x exact dyadic >= 0 (mpf) or interval
        if isinstance(x, mpf) and x == 0: return zero
        return iv.mpf(x) ** e
    def corner(l, u):
        F = lam * (1 - iv.mpf(l[0])) ** j * (1 - iv.mpf(l[1]))
        S = j * pw(u[0], p) + pw(u[1], p)
        if F.b <= 0 or S.b <= 0: return -1  # Psi = 0 there
        return ((F / (1 + F)) ** e2 * S ** e1).b
    def logpsi_pt(c):
        F = lam * (1 - iv.mpf(c[0])) ** j * (1 - iv.mpf(c[1]))
        S = j * pw(c[0], p) + pw(c[1], p)
        return e2 * (iv.log(F) - iv.log(1 + F)) + e1 * iv.log(S)
    def mv(l, u):
        # requires box inside (0..1) x (0..1) with x<1, y<1 and S>0 on box
        if u[0] >= 1 or u[1] >= 1: return None
        X = iv.mpf([l[0], u[0]]); Y = iv.mpf([l[1], u[1]])
        S = j * pw(X, p) + pw(Y, p)
        if S.a <= 0: return None
        F = lam * (1 - X) ** j * (1 - Y)
        A = e2 / (1 + F)
        gx = -A * j / (1 - X) + e1 * j * p * pw(X, pm1) / S
        gy = -A / (1 - Y) + e1 * p * pw(Y, pm1) / S
        c = []
        for g, lo, hi in ((gx, l[0], u[0]), (gy, l[1], u[1])):
            if g.b <= 0: c.append(lo)
            elif g.a >= 0: c.append(hi)
            else: c.append((lo + hi) / 2)
        if (c[0] == 0 and c[1] == 0): return None
        L = logpsi_pt(c)
        dx = iv.mpf([l[0] - c[0], u[0] - c[0]]); dy = iv.mpf([l[1] - c[1], u[1] - c[1]])
        return (L + gx * dx + gy * dy).b
    t0 = time.time()
    stack = [((mpf(0), mpf(0)), (mpf(1), mpf(1)))]
    nb = 0; minw = mpf(1)
    while stack:
        l, u = stack.pop(); nb += 1
        cb = corner(l, u)
        if cb <= T.a: continue
        m = mv(l, u)
        if m is not None and m <= logT.a: continue
        k = 0 if (u[0] - l[0]) >= (u[1] - l[1]) else 1
        w = u[k] - l[k]
        if w < mpf(2) ** -45:
            print(f"  mode {j}: FAIL, unresolved box {l} {u}"); return False
        minw = min(minw, w / 2)
        mid = (l[k] + u[k]) / 2
        u1 = list(u); u1[k] = mid; l2 = list(l); l2[k] = mid
        stack.append((l, tuple(u1))); stack.append((tuple(l2), u))
    print(f"  mode {j} (sup Psi^({j}) on [0,1]^2) vs P_{j+1}={P}: PASS  T={P/2**40:.12f} boxes={nb} min width=2^{float(mp.log(minw,2)):.1f} {time.time()-t0:.1f}s")
    return True

def main():
    if sys.argv[1] == 'cand':
        ln, ld, qn, qd = (int(a) for a in sys.argv[2:6]); delta = mpf(sys.argv[6])
        lam = Fr(ln, ld); q = Fr(qn, qd)
        xs = [xi_hp(lam, q, k) for k in range(1, 7)]
        P = []; m = mpf(0)
        for d in range(1, 6):
            m = max(m, xs[d - 1]); P.append(int(mp.ceil(m * 2 ** 40 * (1 + delta))))
        print("xi(1..6) =", ' '.join(mp.nstr(x, 15) for x in xs))
        print("2^40*alpha(1..5) =", ' '.join(mp.nstr(max(xs[:d]) * 2 ** 40, 15) for d in range(1, 6)))
        print("P", *P)
        return 0
    ln, ld, qn, qd = (int(a) for a in sys.argv[1:5]); P = [int(a) for a in sys.argv[5:10]]
    lam = Fr(ln, ld); q = Fr(qn, qd)
    print(f"node_iv lam={lam} q={q} P={P}")
    ok = all(P[i] <= P[i + 1] for i in range(4))
    print("  P nondecreasing:", ok)
    ok &= prove_mode0(lam, q, P[0])
    for j in range(1, 5):
        ok &= prove_mode_j(lam, q, j, P[j])
    print("NODE_IV", "PASS" if ok else "FAIL")
    return 0 if ok else 1

if __name__ == "__main__":
    sys.exit(main())
