#!/usr/bin/env python3
"""Matrix-free exact certificate for the MPS lower bound (same theorem as hc3_mps_certify.py).

The maps are applied in superoperator form with exact Python integers:
  M_den(X)   = sum_s A_s X A_s^T                  (X a D x D matrix),
  M_num(X)_c = sum_{c'} sum_{b0 != c} B_{b0 c'} X_{c'} B_{b0 c'}^T,
which are the matrices sum_s A_s (x) A_s, resp. the block matrix of hc3_mps_certify.py, acting on
row-major vec(X).  With integer test vectors u, v > 0, Collatz-Wielandt gives
  rho(M_num) >= min_i (M_num u)_i / u_i,  rho(M_den) <= max_i (M_den v)_i / v_i.
"""
import json, sys
from fractions import Fraction as Fr
import numpy as np

SCALE = 2 ** 30
S = [(a, b) for a in range(3) for b in range(3) if a != b]

def obj(M):
    return np.array(M, dtype=object)

def maps(A):
    D = A[0].shape[0]
    B = {}
    for b0 in range(3):
        for b1 in range(3):
            Z = np.zeros((D, D), dtype=object)
            for i, s in enumerate(S):
                if s[0] != b0 and s[1] != b1:
                    Z = Z + A[i]
            B[b0, b1] = Z
    def den(X):
        out = np.zeros((D, D), dtype=object)
        for s in range(6):
            out = out + A[s].dot(X).dot(A[s].T)
        return out
    def num(X):  # X: list of 3 DxD
        out = [np.zeros((D, D), dtype=object) for _ in range(3)]
        for c in range(3):
            for cp in range(3):
                for b0 in range(3):
                    if b0 != c:
                        out[c] = out[c] + B[b0, cp].dot(X[cp]).dot(B[b0, cp].T)
        return out
    Bf = {k: v.astype(float) for k, v in B.items()}
    Af = [a.astype(float) for a in A]
    def denf(X):
        return sum(a @ X @ a.T for a in Af)
    def numf(X):
        out = np.zeros_like(X)
        for c in range(3):
            for cp in range(3):
                for b0 in range(3):
                    if b0 != c:
                        out[c] += Bf[b0, cp] @ X[cp] @ Bf[b0, cp].T
        return out
    return den, num, denf, numf

def perron_float(f, shape):
    x = np.ones(shape)
    for _ in range(20000):
        y = f(x); y /= y.max()
        if np.abs(y - x).max() < 1e-15:
            break
        x = y
    return y

def to_int(x):
    return np.array([max(int(round(t * 2 ** 50)), 1) for t in x.ravel()], dtype=object).reshape(x.shape)

if __name__ == "__main__":
    D = int(sys.argv[1])
    P = np.load(f"results/hc3/mps/P_D{D}.npy")
    Af = np.exp(P - P.max())
    Aint = [[[int(round(x * SCALE)) for x in row] for row in Af[s]] for s in range(6)]
    json.dump({"D": D, "scale": SCALE, "states": S, "A_numerators": Aint},
              open(f"results/hc3/mps/cert_D{D}.json", "w"))
    A = [obj(a) for a in Aint]
    den, num, denf, numf = maps(A)
    sc = float(SCALE) ** 2
    v = to_int(perron_float(lambda X: denf(X) / sc, (D, D)))
    u = to_int(perron_float(lambda X: numf(X) / sc, (3, D, D)))
    Mv = den(v)
    R = max(Fr(int(a), int(b)) for a, b in zip(Mv.ravel(), v.ravel()))
    Mu = num([u[0], u[1], u[2]])
    Mu = np.array(Mu, dtype=object)
    r = min(Fr(int(a), int(b)) for a, b in zip(Mu.ravel(), u.ravel()))
    q = r / R
    lo, hi = Fr(1), Fr(2)
    for _ in range(60):
        mid = (lo + hi) / 2
        lo, hi = (mid, hi) if mid ** 4 <= q else (lo, mid)
    assert lo ** 4 <= q
    import decimal
    decimal.getcontext().prec = 30
    print(f"D={D}: certified W(hc,3) >= {decimal.Decimal(lo.numerator) / decimal.Decimal(lo.denominator)} "
          f"(= {lo.numerator}/{lo.denominator}, rounded down)")
