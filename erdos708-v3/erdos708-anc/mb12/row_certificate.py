#!/usr/bin/env python3
"""Own exact certificate for the ROW INEQUALITY of the 2n-target variant
(Part III of the paper, Lemma F), written from the mathematics only.

Setting, for a fixed M >= 2.  Pc is any set of primes <= M; E_p >= Emin(p) are integers,
    Emin(p) = floor(sqrt(M)/p) + 1  if p^2 <= M,   Emin(p) = 1 otherwise;
z in [0,1]^Pc are prices; k_p = floor(log_p M); for x >= 1
    W(x) = sum z_p v_p(x),  V(x) = sum min(1, z_p v_p(x)),  U = W - V,
    g0(t) = min(1, (t-1)_+),  H = g0(W) - g0(V);
    h_q = sum_{i=2..k_q} H(q^i) + sum_{p != q, j >= 2, p^j q <= M} H(p^j q),
    delta_q = max_{1 <= d <= M/q} g0(V(d)),   c_q = (1 - z_q - h_q - delta_q)_+ .
ROW INEQUALITY:  for every b <= M supported on Pc,
    T(b) := sum_{p | b} (v_p(b)/E_p) c_p  <=  B(b) := (2 - W(b))_+ .

What is used about c_q (all proved in the note; valid whenever c_q > 0):
  (I)   c_q <= 1 - z_q - sum_{i=i0..k_q} (i z_q - 1)                  for 2 <= i0 <= k_q + 1;
  (II)  c_q <= 2 - z_q - W(d) - sum_{i=i0..k_q} (i z_q - 1)           for every d <= M/q supported
        on Pc and max(2, v_q(d) + 2) <= i0 <= k_q + 1;
and c_q <= (2 - z_q - W(d))_+ for all such d, whether or not c_q > 0.

For each b the script accepts one of
  F1: mu(b) := sum v_p(b)/Emin(p) <= 1            (then T <= mu * max c_p <= B(b), by (II) at d = b/p);
  F2: b = q d with q prime, q^2 > M, and mu(d) <= 1/2   (then c_p <= 2(1 - W(d))_+ for p | d by (II)
      at d^2/p <= M/p, and T(b) <= (1 - z_q) + (1 - W(d)) when W(d) < 1, T(b) = c_q/E_q <= B(b) otherwise);
  LP: for every nonempty set Q of primes of b, the linear program
          max  sum_{p in Q} (v_p(b)/Emin(p)) c_p + W(b)
          s.t. 0 <= z_p <= 1 (p | b), c_p >= 0 (p in Q), (I) and (II) for p in Q with d supported on primes(b)
      has optimum <= 2.  The optimum is certified by an explicit dual vector y >= 0 with A^T y >= c and
      b^T y <= 2, checked in exact rational arithmetic independently of the simplex code (weak duality).
If some b is not accepted the script reports FAIL for that M.

Usage: row_certificate.py MLO MHI [NPROC=3] [STEP=1]
"""
import sys, itertools, time
from math import isqrt
from fractions import Fraction as Fr
from multiprocessing import Pool

def factor(b):
    f = {}; p = 2
    while p * p <= b:
        while b % p == 0:
            f[p] = f.get(p, 0) + 1; b //= p
        p += 1 if p == 2 else 2
    if b > 1: f[b] = f.get(b, 0) + 1
    return f

def emin(M, p):
    return isqrt(M) // p + 1 if p * p <= M else 1

def klog(M, p):
    k = 0; q = p
    while q <= M: k += 1; q *= p
    return k

def smooth_upto(primes, X):
    res = [((0,) * len(primes), 1)]
    for idx, p in enumerate(primes):
        new = []
        for e, d in res:
            dd = d; ee = list(e)
            while dd <= X:
                new.append((tuple(ee), dd)); dd *= p; ee[idx] += 1
        res = new
    return res

def simplex_max(c, A, bvec):
    """max c.x, A x <= b, x >= 0, b >= 0. Exact Fractions, Bland's rule. Returns (opt, dual y)."""
    m = len(A); n = len(c)
    T = [[Fr(v) for v in A[i]] + [Fr(1) if j == i else Fr(0) for j in range(m)] + [Fr(bvec[i])] for i in range(m)]
    z = [-Fr(ci) for ci in c] + [Fr(0)] * m + [Fr(0)]
    basis = [n + i for i in range(m)]
    while True:
        pc = next((j for j in range(n + m) if z[j] < 0), None)
        if pc is None: break
        best = None; pr = None
        for i in range(m):
            if T[i][pc] > 0:
                ratio = T[i][-1] / T[i][pc]
                if best is None or ratio < best or (ratio == best and basis[i] < basis[pr]):
                    best = ratio; pr = i
        if pr is None: return None, None
        pv = T[pr][pc]; T[pr] = [t / pv for t in T[pr]]
        for i in range(m):
            if i != pr and T[i][pc] != 0:
                fct = T[i][pc]; T[i] = [a - fct * bq for a, bq in zip(T[i], T[pr])]
        fct = z[pc]; z = [a - fct * bq for a, bq in zip(z, T[pr])]
        basis[pr] = pc
    return z[-1], z[n:n + m]

def lp_ok(M, b, f):
    """True iff for every nonempty Q the LP optimum is certified <= 2 by an exact dual vector."""
    primes = sorted(f); r = len(primes)
    E = [emin(M, p) for p in primes]; k = [klog(M, p) for p in primes]
    cons = {}
    for pi, p in enumerate(primes):
        rows = []
        for i0 in range(2, k[pi] + 2):                                   # (I)
            s = sum(range(i0, k[pi] + 1)); cnt = k[pi] + 1 - i0
            coef = [0] * r; coef[pi] = 1 + s
            rows.append((coef, 1 + cnt))
        others = [p2 for p2 in primes if p2 != p]
        for e, d in smooth_upto(primes, M // p):                         # (II), maximal d only
            if any(d * p2 <= M // p for p2 in others): continue
            for i0 in range(max(2, e[pi] + 2), k[pi] + 2):
                s = sum(range(i0, k[pi] + 1)); cnt = k[pi] + 1 - i0
                coef = list(e); coef[pi] += 1 + s
                rows.append((coef, 2 + cnt))
        cons[pi] = rows
    nlp = 0
    for size in range(1, r + 1):
        for Q in itertools.combinations(range(r), size):
            nv = r + len(Q); A = []; B = []
            for i in range(r):
                row = [0] * nv; row[i] = 1; A.append(row); B.append(1)
            for qi, pi in enumerate(Q):
                for coef, rhs in cons[pi]:
                    row = list(coef) + [0] * len(Q); row[r + qi] = 1
                    A.append(row); B.append(rhs)
            c = [Fr(f[primes[j]]) for j in range(r)] + [Fr(f[primes[pi]], E[pi]) for pi in Q]
            opt, y = simplex_max(c, A, B)
            nlp += 1
            if opt is None: return False, nlp
            # independent exact verification of the dual certificate (weak duality)
            if any(yi < 0 for yi in y): return False, nlp
            for j in range(nv):
                if sum(y[i] * A[i][j] for i in range(len(A)) if y[i] != 0) < c[j]: return False, nlp
            if sum(y[i] * B[i] for i in range(len(A))) > 2: return False, nlp
    return True, nlp

def check_M(M):
    n1 = n2 = n3 = nlp = 0; fails = []
    for b in range(2, M + 1):
        f = factor(b)
        big = [p for p in f if p * p > M]
        if not big:
            if sum(Fr(v, emin(M, p)) for p, v in f.items()) <= 1: n1 += 1; continue
        else:
            fd = dict(f); del fd[big[0]]            # v_q(b) = 1 because q^2 > M >= b
            if sum(Fr(v, emin(M, p)) for p, v in fd.items()) <= Fr(1, 2): n2 += 1; continue
        ok, cnt = lp_ok(M, b, f); nlp += cnt
        if ok: n3 += 1
        else: fails.append(b)
    return M, n1, n2, n3, nlp, fails

if __name__ == '__main__':
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    nproc = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    step = int(sys.argv[4]) if len(sys.argv) > 4 else 1
    t0 = time.time(); tot = [0, 0, 0, 0]; failM = {}
    with Pool(nproc) as pool:
        for M, n1, n2, n3, nlp, fails in pool.imap(check_M, range(lo, hi + 1, step), chunksize=4):
            tot[0] += n1; tot[1] += n2; tot[2] += n3; tot[3] += nlp
            if fails: failM[M] = fails
    print(f"M from {lo} through {hi} step {step}: rows accepted by F1 {tot[0]}, by F2 {tot[1]}, by exact LP {tot[2]} "
          f"({tot[3]} linear programs, each with a verified dual certificate)")
    print(f"M with at least one row not accepted: {len(failM)}")
    if failM:
        ms = sorted(failM); print("failing M:", ms)
        for M in ms[:10] + ms[-5:]: print("  ", M, failM[M])
    print(f"runtime {time.time() - t0:.1f} s")
