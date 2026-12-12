#!/usr/bin/env python3
"""Exact-rational certificate for the MPS lower bound on W(hc,3).

Input: results/hc3/mps/P_D{D}.npy from hc3_mps_lower.py (any matrices will do; the
optimisation is not part of the proof).  We round A = exp(P) to dyadic rationals
A_s = a_s / 2^30 >= 0, write them to results/hc3/mps/cert_D{D}.json, and prove with
exact Fraction arithmetic (Collatz-Wielandt, valid for any nonnegative matrix and
positive test vector):
    rho(M_num) >= r := min_i (M_num u)_i / u_i,
    rho(M_den) <= R := max_i (M_den v)_i / v_i,
then output a rational w with w^4 <= r / R, so that W(hc,3) >= w
(theorem in notes/method.md, section "Tensor-network lower bound").
"""
import json, sys
from fractions import Fraction as Fr
import numpy as np

SCALE = 2 ** 30
S = [(a, b) for a in range(3) for b in range(3) if a != b]

def kron(X, Y):
    n, m = len(X), len(Y)
    return [[X[i // m][j // m] * Y[i % m][j % m] for j in range(n * m)] for i in range(n * m)]

def madd(X, Y):
    return [[x + y for x, y in zip(rx, ry)] for rx, ry in zip(X, Y)]

def build(A, D):
    zero = [[0] * (D * D) for _ in range(D * D)]
    Mden = zero
    for s in range(6):
        Mden = madd(Mden, kron(A[s], A[s]))
    B = {}
    for b0 in range(3):
        for b1 in range(3):
            Z = [[0] * D for _ in range(D)]
            for i, s in enumerate(S):
                if s[0] != b0 and s[1] != b1:
                    Z = madd(Z, A[i])
            B[b0, b1] = Z
    n = 3 * D * D
    Mnum = [[0] * n for _ in range(n)]
    for c in range(3):
        for cp in range(3):
            blk = [[0] * (D * D) for _ in range(D * D)]
            for b0 in range(3):
                if b0 != c:
                    blk = madd(blk, kron(B[b0, cp], B[b0, cp]))
            for i in range(D * D):
                for j in range(D * D):
                    Mnum[c * D * D + i][cp * D * D + j] = blk[i][j]
    return Mden, Mnum

def perron_vec(M):
    Mf = np.array(M, dtype=float)
    v = np.ones(len(M))
    for _ in range(5000):
        w = Mf @ v
        w /= w.max()
        if np.abs(w - v).max() < 1e-15:
            break
        v = w
    return [Fr(max(int(round(x * 2 ** 50)), 1), 2 ** 50) for x in w]

def cw(M, v):
    ratios = [sum(Fr(m) * x for m, x in zip(row, v)) / vi for row, vi in zip(M, v)]
    return min(ratios), max(ratios)

def fourth_root_floor(q, bits=60):
    lo, hi = Fr(1), Fr(2)
    assert lo ** 4 <= q < hi ** 4
    for _ in range(bits):
        mid = (lo + hi) / 2
        if mid ** 4 <= q:
            lo = mid
        else:
            hi = mid
    return lo

if __name__ == "__main__":
    D = int(sys.argv[1])
    P = np.load(f"results/hc3/mps/P_D{D}.npy")
    A = np.exp(P - P.max())
    Aint = [[[int(round(x * SCALE)) for x in row] for row in A[s]] for s in range(6)]
    json.dump({"D": D, "scale": SCALE, "states": S, "A_numerators": Aint},
              open(f"results/hc3/mps/cert_D{D}.json", "w"))
    Mden, Mnum = build(Aint, D)          # integer matrices (scale cancels in the ratio)
    r, _ = cw(Mnum, perron_vec(Mnum))
    _, R = cw(Mden, perron_vec(Mden))
    q = r / R                            # both maps are quadratic in A: the scale cancels
    w = fourth_root_floor(q)
    assert w ** 4 <= q
    print(f"D={D}: rho(M_num) >= {float(r):.15e}, rho(M_den) <= {float(R):.15e}")
    print(f"D={D}: certified W(hc,3) >= {w.numerator}/{w.denominator} = {float(w):.13f} (rounded down below)")
    import decimal
    decimal.getcontext().prec = 30
    print(f"D={D}: decimal floor {decimal.Decimal(w.numerator) / decimal.Decimal(w.denominator)}")
