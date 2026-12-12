"""Corollary B' (site percolation from Corollary 1' and Theorem 2, via Georgakopoulos-Panagiotis).
G-P relation (arXiv:2107.06272 eq. (1), proved in arXiv:1908.03426): lambda_d >= f(r(p_c)),
f(r) = (1+r)^(1+r)/r^r increasing, r(p) = (1-p)/p.  So lambda_d <= L and f(r*) > L give
r(p_c) < r*, i.e. p_c > 1/(1+r*).  With r* = 2d - 7/2 + C/d this is p_c > 1/(2d - 5/2 + C/d).

(i)  C = 29/20, every d >= 2, from L = (2d-3)e + 7e/(5d)  (Corollary 1').
     Ball arithmetic for 2 <= d <= 40; d >= 35 by the hand lemma (printed below).
(ii) C = 6/5 and C = 23/20 for d >= D, from Theorem 2: L = (2d-3)e + 53e/(48d) + 15e/(4d^2).
     Ball arithmetic from 13 to 1500 finds D; beyond 1500 the hand lemma. Also C = 57/50 < 55/48.
(iii) per-d table from the best per-d polycube bounds (rounded up to 1e-4, then checked in balls).
Hand lemma: for r >= 1, f(r)/e >= r + 1/2 - 1/(24r) - 1/(3r^2) - 1/(8r^3)  (proof in notes/site-percolation.md 3.4);
also spot-checked here in balls on a grid (not part of the proof)."""
import json, gzip, os
ROOT = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..')
from fractions import Fraction as Fr
from flint import arb, fmpq, ctx
ctx.prec = 256
E = arb(1).exp()

def f(r):
    return ((1 + r) * (1 + r).log() - r * r.log()).exp()

def holds(d, C, L):
    r = arb(2 * d) - fmpq(7, 2) + arb(C.numerator) / (C.denominator * d)
    return bool(f(r) > L)

def L75(d):
    return (2 * d - 3) * E + 7 * E / (5 * d)

def LT2(d):
    return (2 * d - 3) * E + 53 * E / (48 * d) + 15 * E / (4 * d * d)

def hand_lemma_spot():
    for k in range(1, 400):
        r = arb(k) / 4 + 1 if k < 200 else arb(10) ** (2 + (k - 200) // 20)
        x = 1 / r
        rhs = r + fmpq(1, 2) - x / 24 - x * x / 3 - x ** 3 / 8
        assert f(r) / E > rhs, k
    print("[lemma] f(r)/e >= r + 1/2 - 1/(24r) - 1/(3r^2) - 1/(8r^3): spot-checked at 399 points in [1.25, 1e11]")

def tail_ok(C, K0, d):
    # hand inequality at d with r >= r_low := 2d - 7/2: (C - K0)/d - 15/(4d^2)*[K0 != 7/5] > 1/(24 r) + 1/(3 r^2) + 1/(8 r^3)
    rl = Fr(2 * d) - Fr(7, 2)
    extra = Fr(0) if K0 == Fr(7, 5) else Fr(15, 4 * d * d)
    return (C - K0) / d - extra > 1 / (24 * rl) + 1 / (3 * rl ** 2) + 1 / (8 * rl ** 3)

def tail_from(C, K0, d0):
    # (C-K0)/d - extra - RHS(d) is, times d, increasing in d for d >= d0 (each negative term times d decreases), so one check suffices
    assert tail_ok(C, K0, d0)
    return d0

if __name__ == "__main__":
    hand_lemma_spot()
    # (i)
    C = Fr(29, 20)
    for d in range(2, 41):
        assert holds(d, C, L75(d)), d
    tail_from(C, Fr(7, 5), 35)
    print("[i] p_c > 1/(2d - 5/2 + 29/(20d)) for every d >= 2: balls on [2,40], hand bound for d >= 35")
    # (ii)
    for C in (Fr(6, 5), Fr(23, 20), Fr(57, 50)):
        bad = [d for d in range(13, 1501) if not holds(d, C, LT2(d))]
        D = (max(bad) + 1) if bad else 13
        tail_from(C, Fr(53, 48), 1500)
        print(f"[ii] C = {C}: holds for d in [{D}, 1500] in balls (fails at d = {max(bad) if bad else None}); hand bound for d >= 1500")
    # (iii) per-d table
    best = {}
    c2 = json.load(gzip.open(os.path.join(ROOT, 'results/window-check-cert-d2.json.gz')))
    best[2] = (1 / Fr(c2['x']), 'window cert')
    best[3] = (Fr(92620, 10000), 'window, Theorem W')
    best[4] = (Fr(143944, 10000), 'window')
    best[5] = (Fr(196531, 10000), 'window')
    for c in json.load(open(os.path.join(ROOT, 'results/certs-d2-12.json'))):
        if 6 <= c['d'] <= 12:
            best[c['d']] = (Fr(c['bound_1_over_x']), 'Theorem 1 cert')
    for d in range(2, 13):
        v, src = best[d]
        Lv = arb(v.numerator) / v.denominator
        lo, hi = Fr(0), Fr(3)
        while hi - lo > Fr(1, 10000):
            mid = (lo + hi) / 2
            if holds(d, mid, Lv): hi = mid
            else: lo = mid
        Cd = Fr(int(hi * 10000) + 1, 10000)
        assert holds(d, Cd, Lv)
        p = 1 / (Fr(2 * d) - Fr(5, 2) + Cd / d)
        print(f"d={d:2d} ({src:17s} {float(v):.5f}): C_d <= {float(Cd):.4f}, p_c > {float(p):.6f}")
    for d in (13, 20, 40, 100, 1000):
        lo, hi = Fr(0), Fr(3)
        while hi - lo > Fr(1, 10000):
            mid = (lo + hi) / 2
            if holds(d, mid, LT2(d)): hi = mid
            else: lo = mid
        print(f"d={d:4d} (Theorem 2): C_d <= {float(hi):.4f}")
    print("asymptotic: C_d -> 53/48 + 1/48 = 9/8 from Theorem 2")
