"""Interval certification of the Hoelder-automaton loop-erasure lower bound
(notes/z3-lower-opus.md, Theorem 2 and Sec. 6).  Needs python-flint (Arb).

  python z3_certify.py --d 3 --k 10 --p 13 [--workers 2]

Steps
1. Green function enclosures (Arb balls) for C(x) = d int_0^inf prod_i e^{-u} I_{x_i}(u) du,
   |x|_1 <= k + 3:
     * int_0^T by acb.integral (rigorous; integrand entire), T = 10^10;
     * tail(x) = int_T^inf prod f = (2pi)^-d int_torus cos(k.x) e^{-T Phi}/Phi dk,
       Phi = sum(1 - cos k_i), satisfies tail(0) - eps(x) <= tail(x) <= tail(0) with
       eps(x) = (2pi)^-d (|x|_2^2 pi^2/4) (pi^3/(2T))^{d/2}  (1 - cos t <= t^2/2,
       Phi >= 2|k|^2/pi^2);
     * tail(0): d = 3 from Watson's closed form C(0) = sqrt6/(32 pi^3) G(1/24)G(5/24)G(7/24)G(11/24)
       (tail(0) = C(0)/3 - int_0^T f_0^3); d >= 4: 0 <= tail(0) <= U(T) (same Phi bound).
2. Edge Green function (Lemma A) and taboo Schur complements (Lemma B) in Arb
   (arb_mat.solve is rigorous); upper ends of the loop weights w(q, b).
3. Exact Collatz-Wielandt: integer weights W = ceil(w_up^p 2^60), integer x > 0,
   lambda = max_s (T x)_s / (2^60 x_s) as an exact fraction.
4. mu >= (2d-1) ((2d-1)/lambda)^(1/(p-1)) evaluated in Arb, lower end reported.
"""

import argparse
import math
import multiprocessing as mp
import sys
import time
from fractions import Fraction

import numpy as np

import flint
from flint import acb, arb, arb_mat, ctx

import z3_lower as zl

PREC = 128
TEXP = 10  # T = 10^TEXP


def green_arb(d, R, T=10.0 ** TEXP, log=print):
    ctx.prec = PREC
    tol = arb(2) ** -90
    lnT = arb(T).log()
    keys = list(zl.SRWGreen._keys(d, R))

    def integral(key):
        def f_u(u, analytic):
            r = acb(1)
            for n in key:
                r *= u.bessel_i(n, scaled=True)
            return r

        def f_v(v, analytic):
            e = v.exp()
            r = e
            for n in key:
                r *= e.bessel_i(n, scaled=True)
            return r
        a = acb.integral(f_u, 0, 1, rel_tol=tol)
        b = acb.integral(f_v, 0, lnT, rel_tol=tol)
        return (a + b).real

    t0 = time.time()
    I = {}
    for key in keys:
        I[key] = integral(key)
    pi = arb.pi()
    Tb = arb(T)
    if d == 3:
        g = lambda q: (arb(q) / 24).gamma()
        c0 = arb(6).sqrt() / (32 * pi ** 3) * g(1) * g(5) * g(7) * g(11)
        tail0 = c0 / 3 - I[(0, 0, 0)]
        log(f'  Watson C(0) = {c0.str(20)}; tail(0) = {tail0.str(10)}')
    else:
        a = 2 * Tb / pi ** 2
        b = 2 / pi ** 2
        S = 2 * pi ** (arb(d) / 2) / (arb(d) / 2).gamma()
        U = (2 * pi) ** (-d) * (S / b) * ((arb(d) - 2) / 2).gamma() / (2 * a ** ((arb(d) - 2) / 2))
        tail0 = arb(0).union(U)
        log(f'  tail(0) in [0, {U.str(5)}]')
    C = {}
    for key in keys:
        x2 = sum(n * n for n in key)
        eps = (2 * pi) ** (-d) * (arb(x2) * pi ** 2 / 4) * (pi ** 3 / (2 * Tb)) ** (arb(d) / 2)
        tail = tail0.union(tail0 - eps)
        C[key] = d * (I[key] + tail)
    log(f'  {len(keys)} Green values (|x|_1 <= {R}) in {time.time() - t0:.1f}s; '
        f'max radius {max(float(c.rad()) for c in C.values()):.2e}')
    return C


class NRWArb:
    def __init__(self, d, C, R):
        self.d = d
        self.C = C
        self.R = R
        self.dirs = zl.directions(d)
        self.neg = [self.dirs.index(tuple(-c for c in a)) for a in self.dirs]
        q = 2 * d - 1
        self.z = arb(1) / q
        z = self.z
        self.K = z / ((1 - z * z) * (1 + q * z * z))
        self.inv1mz2 = 1 / (1 - z * z)
        self.cache = {}

    def c(self, x):
        key = tuple(sorted((abs(v) for v in x), reverse=True))
        return self.C[key]

    def G(self, ia, ib, X):
        k = (ia, ib, X)
        v = self.cache.get(k)
        if v is not None:
            return v
        a, b = self.dirs[ia], self.dirs[ib]
        z = self.z
        sub = lambda u, w: tuple(p - q for p, q in zip(u, w))
        add = lambda u, w: tuple(p + q for p, q in zip(u, w))
        v = self.K * (self.c(sub(X, b)) - z * self.c(X) - z * self.c(add(sub(X, b), a))
                      + z * z * self.c(add(X, a)))
        if ia == ib and all(t == 0 for t in X):
            v = v + self.inv1mz2
        if self.neg[ia] == ib and X == b:
            v = v - z * self.inv1mz2
        self.cache[k] = v
        return v

    def mat(self, S1, S2):
        return arb_mat([[self.G(a1, a2, tuple(p - q for p, q in zip(h2, h1)))
                         for (h2, a2) in S2] for (h1, a1) in S1])

    def weights(self, A):
        """Arb balls of Ct(A, e) for every neighbour e not in A."""
        d = self.d
        A = [tuple(a) for a in A]
        Aset = set(A)
        U = [(f, i) for i, f in enumerate(self.dirs)]
        V = [((0,) * d, i) for i in range(2 * d)]
        M = self.mat(U, V)
        if A:
            Kst = zl.taboo_states(A, self.dirs, entering=True)
            X = self.mat(Kst, Kst).solve(self.mat(Kst, V))
            M = M - self.mat(U, Kst) * X
        rows = [i for i, f in enumerate(self.dirs) if f not in Aset]
        colsum = [sum((M[i, j] for i in rows), arb(0)) for j in range(2 * d)]
        tot = sum(colsum, arb(0))
        out = {}
        for e in self.dirs:
            if e in Aset:
                continue
            bad = self.dirs.index(tuple(-c for c in e))
            out[e] = 1 + self.z * (tot - colsum[bad])
        return out


def upper_float(b):
    """A float >= every point of the arb ball b (|b| ~ 1)."""
    m, r = float(b.mid()), float(b.rad())
    if not (math.isfinite(m) and math.isfinite(r)) or r > 1e-8:
        raise ValueError(f'ball too wide: {b}')
    return (m + r) * (1 + 1e-15) + 1e-300


# --- worker plumbing (fork: globals inherited) ---
_W = {}


def _work(chunk):
    nrw, states, positions = _W['nrw'], _W['states'], _W['positions']
    out = []
    for i in chunk:
        verts = positions(states[i])
        ws = nrw.weights(verts[:-1])
        out.append((i, {e: (upper_float(b), float(b.mid())) for e, b in ws.items()}))
    return out


def certify(d, k, p, mode='window', workers=1, log=print, store=None):
    t0 = time.time()
    ctx.prec = PREC
    R = k + 3
    C = green_arb(d, R, log=log)
    nrw = NRWArb(d, C, R)
    states, trans, positions = zl.build_automaton(d, k, mode)
    n = len(states)
    log(f'  automaton: {n} states, {len(trans)} transitions ({time.time() - t0:.1f}s)')
    _W.update(nrw=nrw, states=states, positions=positions)
    idx = list(range(n))
    chunks = [idx[j:j + 500] for j in range(0, n, 500)]
    wts = {}
    if workers > 1:
        with mp.get_context('fork').Pool(workers) as pool:
            for res in pool.imap_unordered(_work, chunks):
                for i, w in res:
                    wts[i] = w
    else:
        for ch in chunks:
            for i, w in _work(ch):
                wts[i] = w
    log(f'  interval loop weights done ({time.time() - t0:.1f}s)')
    src = np.array([t[0] for t in trans])
    dst = np.array([t[1] for t in trans])
    mult = [t[2] for t in trans]
    wup = [wts[t[0]][t[3]][0] for t in trans]
    wmid = np.array([wts[t[0]][t[3]][1] for t in trans])
    # float Perron vector for T_p (mid weights), shifted power iteration
    vals = np.array(mult, dtype=float) * wmid ** p
    x = np.ones(n)
    c = 0.5 * float(np.bincount(src, weights=vals, minlength=n).max())
    for _ in range(50000):
        y = np.bincount(src, weights=vals * x[dst], minlength=n) + c * x
        y = np.maximum(y / y.max(), 1e-300)
        if np.max(np.abs(y - x) / y) < 1e-14:
            x = y
            break
        x = y
    lam_f = float(np.max(np.bincount(src, weights=vals * x[dst], minlength=n) / x))
    # exact integer certificate
    SH = 60
    Wint = []
    for wu, m in zip(wup, mult):
        num, den = wu.as_integer_ratio()
        Wint.append(m * (-((-(num ** p) << SH) // den ** p)))
    xi = [int(v * 2.0 ** 40) + 1 for v in x]
    srcl, dstl = src.tolist(), dst.tolist()

    def Tx(xv):
        out = [0] * n
        for s, t, w in zip(srcl, dstl, Wint):
            out[s] += w * xv[t]
        return out
    lp = Fraction(lam_f * (1 + 1e-9)).limit_denominator(10 ** 12)
    P, Q = lp.numerator, lp.denominator
    for _ in range(4):
        y = Tx(xi)
        # x <- max(x, ceil(Tx / (2^SH lam')))
        xi = [max(a, -((-yy * Q) // (P << SH))) for a, yy in zip(xi, y)]
    y = Tx(xi)
    lam = max(Fraction(yy, xx << SH) for yy, xx in zip(y, xi))
    beta = 2 * d - 1
    lb = arb(lam.numerator) / arb(lam.denominator)
    bound = beta * ((arb(beta) / lb).log() / (p - 1)).exp()
    lo = float(bound.lower()) * (1 - 1e-15)
    if store:
        _store_certificate(store, d, k, p, mode, states, trans, wts, xi, lam, SH, lo, n)
    log(f'CERT d={d} mode={mode} k={k} p={p}: states={n} lambda_p <= {float(lam):.12f} '
        f'(exact fraction, {lam.numerator.bit_length()}-bit num; float {lam_f:.12f}); '
        f'mu >= {math.floor(lo * 1e9) / 1e9:.9f} (rounded DOWN; lower end {lo:.12f})  [{time.time() - t0:.1f}s]')
    return lo, lam


def _store_certificate(outdir, d, k, p, mode, states, trans, wts, xi, lam, SH, lo, n):
    """Write the full certificate (added 2026-12-06): automaton, weight upper bounds, x, lambda.
    Format (all gzip text):
      states.txt.gz  line i: state i as its canonical step word, steps 'ax:sg' joined by ',' ('' = root)
      weights.txt.gz line: i <tab> step vector e (comma ints) <tab> float.hex(w_up(i, e))
      trans.txt.gz   line: src <tab> dst <tab> mult <tab> step vector e (comma ints)
      x.txt.gz       line i: integer x_i > 0
      meta.json      d, k, p, mode, SH, counts, lambda = num/den, bound lower end.
    The claim to check: for every state s, sum over transitions t from s of
      mult_t * ceil(w_up(s, e_t)^p * 2^SH) * x[dst_t]  <=  lambda * 2^SH * x_s,
    and mu >= (2d-1) ((2d-1)/lambda)^(1/(p-1))."""
    import gzip, json, os
    os.makedirs(outdir, exist_ok=True)
    with gzip.open(os.path.join(outdir, 'states.txt.gz'), 'wt') as f:
        for s in states:
            f.write(','.join(f'{ax}:{sg}' for ax, sg in s) + '\n')
    with gzip.open(os.path.join(outdir, 'weights.txt.gz'), 'wt') as f:
        for i in range(n):
            for e in sorted(wts[i]):
                f.write(f"{i}\t{','.join(map(str, e))}\t{float.hex(wts[i][e][0])}\n")
    with gzip.open(os.path.join(outdir, 'trans.txt.gz'), 'wt') as f:
        for (i, j, m, e) in trans:
            f.write(f"{i}\t{j}\t{m}\t{','.join(map(str, e))}\n")
    with gzip.open(os.path.join(outdir, 'x.txt.gz'), 'wt') as f:
        for v in xi:
            f.write(f'{v}\n')
    meta = dict(d=d, k=k, p=p, mode=mode, SH=SH, states=n, transitions=len(trans),
                lambda_num=str(lam.numerator), lambda_den=str(lam.denominator),
                mu_lower_end=repr(lo), python_flint=flint.__version__, prec=PREC, T_exp=TEXP)
    with open(os.path.join(outdir, 'meta.json'), 'w') as f:
        json.dump(meta, f, indent=1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--d', type=int, default=3)
    ap.add_argument('--k', default='4')
    ap.add_argument('--p', default='13', help='integer p, or comma list matching --k')
    ap.add_argument('--mode', default='window')
    ap.add_argument('--workers', type=int, default=1)
    ap.add_argument('--store', default=None, help='directory: write the full certificate (one subdir per run)')
    a = ap.parse_args()
    print('python-flint', flint.__version__, 'prec', PREC, 'T = 1e%d' % TEXP)
    ks = [int(t) for t in a.k.split(',')]
    ps = [int(t) for t in a.p.split(',')]
    if len(ps) == 1:
        ps = ps * len(ks)
    for k, p in zip(ks, ps):
        st = None if not a.store else f'{a.store}/d{a.d}_{a.mode}_k{k}_p{p}'
        certify(a.d, k, p, a.mode, a.workers, store=st)
        sys.stdout.flush()


if __name__ == '__main__':
    main()
