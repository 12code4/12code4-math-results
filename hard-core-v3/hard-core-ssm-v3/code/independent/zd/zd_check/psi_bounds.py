#!/usr/bin/env python3
"""Rigorous upper bounds P_d >= 2^40 alpha_{lambda,q}(d), d = 1..Dmax (indep-zd-check, 2026-12-07).

Written from paper/draft.tex Section 3 only:
  a = q/(q-1), p = a/2, G(F) = F/(1+F),
  Psi_d(t) = G(lambda prod(1-t_i))^{q/2} (sum t_i^p)^{q/a},   q/a = q-1,
  alpha(d) = sup_{t in [0,1)^d} Psi_d(t).
  Lemma 3.2 (two-value reduction, proved in the paper):
    alpha(1) = xi_q(1) = ((s-1)/(s+1))^{q/2}, s = sqrt(1+lambda);
    alpha(d) = max_{1<=j<=d-1} sup_{[0,1]^2} Psi^(j)(x,y),
    Psi^(j)(x,y) = G(lambda (1-x)^j (1-y))^{q/2} (j x^p + y^p)^{q-1}.

Branch and bound with Arb ball arithmetic (python-flint, 80 bits). On a box [x0,x1]x[y0,y1]:
  Psi^(j) <= G(lambda(1-x0)^j(1-y0))^{q/2} (j x1^p + y1^p)^{q-1}
because G is increasing and the second factor is increasing in x and y. Box corners are dyadic and exact.
The reported bound is the maximum of the rigorous upper bounds of all boxes alive at termination
(every point of [0,1]^2 lies in a box that was either kept or split into kept boxes).
Lower values (for the stopping rule and the reported gap only) are float evaluations at box centres.

usage: psi_bounds.py lam q Dmax out.txt [tol]
  lam, q as fractions like 27/50.
"""
import sys, heapq, math, time
from fractions import Fraction
from flint import arb, fmpq, ctx
from multiprocessing import Pool

ctx.prec = 80


def frac_arb(fr):
    return arb(fmpq(fr.numerator, fr.denominator))


def upper_exact(a):
    """exact Fraction >= every point of the ball a"""
    man, ex = a.upper().man_exp()
    return Fraction(int(man)) * (Fraction(2) ** int(ex))


def family(args):
    """rigorous upper bound for sup_{[0,1]^2} Psi^(j); depth-first branch and bound.
    Box bound = min(corner bound, mean-value bound), both in log space:
      f = log Psi^(j) = (q/2) log G(F) + (q-1) log S,  F = lam (1-x)^j (1-y),  S = j x^p + y^p,
      df/dx = -(q/2) j / ((1+F)(1-x)) + (q-1) j p x^(p-1) / S,
      df/dy = -(q/2)   / ((1+F)(1-y)) + (q-1)   p y^(p-1) / S.
    On a box, (1+F)(1-x) and (1+F)(1-y) are decreasing in x and y, F decreasing, S increasing,
    x^(p-1) increasing (p > 1), which gives enclosures of both partials from the corner values.
    Mean-value bound: if the x-partial is <= 0 on the box expand at x0, if >= 0 at x1, else at the
    midpoint with error (hx/2) max(g_hi, -g_lo); same in y; f(px,py) evaluated in Arb.
    A box is a leaf when its bound is <= log(best) + log(1+tol); the result is the maximum of the
    leaf bounds (every point of [0,1]^2 lies in some leaf)."""
    j, lam_s, q_s, tol, L0 = args[:5]
    lam = Fraction(lam_s); q = Fraction(q_s)
    A_lam = frac_arb(lam)
    a = q / (q - 1); p = a / 2
    A_p = frac_arb(p); A_pm1 = frac_arb(p - 1); A_h = frac_arb(q) / 2; A_qm1 = frac_arb(q - 1)
    fl_lam, fl_q, fl_p = float(lam), float(q), float(p)
    TWO = arb(2)
    cache = {}

    def dy(k, L):   # exact dyadic k/2^L as arb
        return arb(k) / TWO ** L

    def powp(k, L, A_e):   # (k/2^L)^e, k >= 0, e > 0
        key = (k, L, id(A_e))
        v = cache.get(key)
        if v is None:
            v = arb(0) if k == 0 else (A_e * dy(k, L).log()).exp()
            cache[key] = v
        return v

    def fval(x, y):
        F = fl_lam * (1 - x) ** j * (1 - y)
        s = j * x ** fl_p + y ** fl_p
        if s <= 0 or F <= 0:
            return 0.0
        return (F / (1 + F)) ** (fl_q / 2) * s ** (fl_q - 1)

    # float search for a good lower value (pruning only)
    best = 0.0
    n = 400
    for ix in range(n + 1):
        for iy in range(n + 1):
            v = fval(ix / n, iy / n)
            if v > best:
                best, bx, by = v, ix / n, iy / n
    h = 1.0 / n
    for _ in range(60):
        for (ddx, ddy) in ((h, 0), (-h, 0), (0, h), (0, -h), (h, h), (-h, -h), (h, -h), (-h, h)):
            xx, yy = min(max(bx + ddx, 0.0), 1.0), min(max(by + ddy, 0.0), 1.0)
            v = fval(xx, yy)
            if v > best:
                best, bx, by = v, xx, yy
        h *= 0.7
    logthr = math.log(best) + math.log1p(tol)

    def F_at(kx, ky, L):
        return A_lam * (dy(2 ** L - kx, L) ** j) * dy(2 ** L - ky, L)

    def logf_at(kx, ky, L):   # arb log Psi at the dyadic point (kx/2^L, ky/2^L); None if Psi = 0
        if kx == 0 and ky == 0:
            return None
        if kx == 2 ** L or ky == 2 ** L:
            return None
        F = F_at(kx, ky, L)
        S = j * powp(kx, L, A_p) + powp(ky, L, A_p)
        return A_h * (F / (1 + F)).log() + A_qm1 * S.log()

    def bound(L, kx, ky):
        """upper bound (exact arb) of log Psi on the box, or None if Psi = 0 on the box."""
        N = 2 ** L
        if kx + 1 == 0 and ky + 1 == 0:
            return None
        F00 = F_at(kx, ky, L)
        S11 = j * powp(kx + 1, L, A_p) + powp(ky + 1, L, A_p)
        corner = (A_h * (F00 / (1 + F00)).log() + A_qm1 * S11.log()).upper()
        if kx + 1 == N or ky + 1 == N or (kx == 0 and ky == 0):
            return corner
        F11 = F_at(kx + 1, ky + 1, L)
        S00 = j * powp(kx, L, A_p) + powp(ky, L, A_p)
        x0, x1, y0, y1 = dy(kx, L), dy(kx + 1, L), dy(ky, L), dy(ky + 1, L)
        t1x_lo = -(A_h * j / ((1 + F11) * (1 - x1)))
        t1x_hi = -(A_h * j / ((1 + F00) * (1 - x0)))
        t2x_lo = A_qm1 * j * A_p * powp(kx, L, A_pm1) / S11
        t2x_hi = A_qm1 * j * A_p * powp(kx + 1, L, A_pm1) / S00
        t1y_lo = -(A_h / ((1 + F11) * (1 - y1)))
        t1y_hi = -(A_h / ((1 + F00) * (1 - y0)))
        t2y_lo = A_qm1 * A_p * powp(ky, L, A_pm1) / S11
        t2y_hi = A_qm1 * A_p * powp(ky + 1, L, A_pm1) / S00
        gx_lo = (t1x_lo + t2x_lo).lower(); gx_hi = (t1x_hi + t2x_hi).upper()
        gy_lo = (t1y_lo + t2y_lo).lower(); gy_hi = (t1y_hi + t2y_hi).upper()
        half = arb(1) / TWO ** (L + 1)
        err = arb(0)
        if gx_hi <= 0:
            px = 2 * kx
        elif gx_lo >= 0:
            px = 2 * kx + 2
        else:
            px = 2 * kx + 1
            err += half * (gx_hi if gx_hi > -gx_lo else -gx_lo)
        if gy_hi <= 0:
            py = 2 * ky
        elif gy_lo >= 0:
            py = 2 * ky + 2
        else:
            py = 2 * ky + 1
            err += half * (gy_hi if gy_hi > -gy_lo else -gy_lo)
        fc = logf_at(px, py, L + 1)
        if fc is None:
            return corner
        mv = (fc + err).upper()
        return mv if mv < corner else corner

    if len(args) > 5 and args[5]:   # self-test: bound >= float values on a 9x9 grid in random boxes
        import random
        rnd = random.Random(12345 + j)
        worst = 0.0; ntest = args[5]
        for _ in range(ntest):
            L = rnd.randint(1, 22)
            kx = rnd.randrange(2 ** L); ky = rnd.randrange(2 ** L)
            if rnd.random() < 0.5:   # bias towards the maximiser
                kx = min(int(bx * 2 ** L), 2 ** L - 1); ky = min(int(by * 2 ** L), 2 ** L - 1)
                kx = max(0, min(2 ** L - 1, kx + rnd.randint(-2, 2))); ky = max(0, min(2 ** L - 1, ky + rnd.randint(-2, 2)))
            ub = bound(L, kx, ky)
            mx = max(fval((kx + i / 8) / 2 ** L, (ky + k / 8) / 2 ** L) for i in range(9) for k in range(9))
            if mx > 0:
                lu = float(ub.mid()) if ub is not None else -1e300
                worst = max(worst, math.log(mx) - lu)
        return j, worst, ntest
    t0 = time.time()
    nbox = 0; nleaf = 0
    Umax = None
    stack = [(L0, kx, ky) for kx in range(2 ** L0) for ky in range(2 ** L0)]
    while stack:
        L, kx, ky = stack.pop()
        nbox += 1
        cval = fval((kx + 0.5) / 2 ** L, (ky + 0.5) / 2 ** L)
        if cval > best:
            best = cval
            logthr = math.log(best) + math.log1p(tol)
        ub = bound(L, kx, ky)
        if ub is None:
            nleaf += 1
            continue
        if float(ub.mid()) <= logthr:
            nleaf += 1
            if Umax is None or ub > Umax:
                Umax = ub
            continue
        if L >= 48:
            raise RuntimeError("depth limit at box %r" % ((L, kx, ky),))
        for ddx in (0, 1):
            for ddy in (0, 1):
                stack.append((L + 1, 2 * kx + ddx, 2 * ky + ddy))
    U = upper_exact(Umax.exp())
    return j, U, best, nbox, nleaf, time.time() - t0


def alpha1(lam_s, q_s, tol):
    lam = Fraction(lam_s); q = Fraction(q_s)
    s = (1 + frac_arb(lam)).sqrt()
    closed = ((s - 1) / (s + 1)) ** (frac_arb(q) / 2)
    U_closed = upper_exact(closed)
    # 1D branch and bound cross-check of sup_t (t G(lam(1-t)))^{q/2}
    A_lam = frac_arb(lam); A_h = frac_arb(q) / 2
    fl_lam, fl_q = float(lam), float(q)
    def ub(L, k):
        t1 = arb(k + 1) / arb(2) ** L
        F = A_lam * (arb(2 ** L - k) / arb(2) ** L)
        return A_h * (t1 * F / (1 + F)).log()
    def fv(t):
        F = fl_lam * (1 - t)
        return (t * F / (1 + F)) ** (fl_q / 2) if t > 0 and F > 0 else 0.0
    heap = []; best = 0.0
    for k in range(64):
        u = ub(6, k); heapq.heappush(heap, (-float(u.upper().mid()), 6, k, u)); best = max(best, fv((k + .5) / 64))
    while True:
        negu, L, k, u = heap[0]
        if -negu <= math.log(best) + math.log1p(tol):
            break
        heapq.heappop(heap)
        for dk in (0, 1):
            k2 = 2 * k + dk
            if k2 + 1 > 2 ** (L + 1):
                continue
            u2 = ub(L + 1, k2)
            heapq.heappush(heap, (-float(u2.upper().mid()), L + 1, k2, u2)); best = max(best, fv((k2 + .5) / 2 ** (L + 1)))
    U_bb = max(upper_exact(e[3].exp()) for e in heap)
    return U_closed, U_bb, float(closed.mid())


def selftest(lam_s, q_s, Dmax, ntest=20000):
    with Pool(2) as pool:
        for (j, worst, n) in pool.imap_unordered(family, [(j, lam_s, q_s, 1e-6, 4, ntest) for j in range(1, Dmax)]):
            print(f"selftest j={j}: {n} random boxes, max(log fval - log bound) = {worst:.3e} (must be <= ~1e-15)", flush=True)


def main():
    if sys.argv[1] == "selftest":
        selftest(sys.argv[2], sys.argv[3], int(sys.argv[4])); return
    lam_s, q_s, Dmax, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
    tol = float(sys.argv[5]) if len(sys.argv) > 5 else 2e-6
    nproc = int(sys.argv[6]) if len(sys.argv) > 6 else 2
    t0 = time.time()
    U1c, U1bb, a1 = alpha1(lam_s, q_s, tol)
    lines = [f"# psi_bounds.py lam={lam_s} q={q_s} Dmax={Dmax} tol={tol} (python-flint arb, 80 bits)",
             f"# alpha(1): closed form upper {float(U1c):.15g}; 1D B&B upper {float(U1bb):.15g} (closed-form value {a1:.15g})"]
    if U1bb < U1c * (1 - 1e-12):
        lines.append("# WARNING: 1D B&B bound below closed form -- inconsistent")
    res = {}
    with Pool(nproc) as pool:
        for (j, U, best, nbox, nalive, secs) in pool.imap_unordered(
                family, [(j, lam_s, q_s, tol, 4) for j in range(1, Dmax)]):
            res[j] = U
            lines.append(f"# family j={j}: rigorous sup <= {float(U):.15g}, best point {best:.15g}, rel gap {float(U)/best-1:.2e}, boxes {nbox}, alive {nalive}, {secs:.1f}s")
            print(lines[-1], flush=True)
    P = {}
    two40 = Fraction(2) ** 40
    def ceil(fr):
        return -((-fr.numerator) // fr.denominator)
    P[1] = ceil(U1c * two40)
    for d in range(2, Dmax + 1):
        U = max(res[j] for j in range(1, d))
        P[d] = ceil(U * two40)
    for d in range(1, Dmax + 1):
        lines.append(f"{d} {P[d]}")
    lines.append(f"# total {time.time()-t0:.1f}s")
    open(out, "w").write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
