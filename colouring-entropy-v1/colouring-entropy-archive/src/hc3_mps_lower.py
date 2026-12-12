#!/usr/bin/env python3
"""Variational lower bound for W(hc,3) from a nonnegative MPS (exploratory, float64).

Column transfer of the brick-wall honeycomb: Y = D0 F D1 F D0 = S^T S, S = D1 F D0,
column a in [3]^K, D0 = constraints a_{2t} != a_{2t+1}, D1 = a_{2t+1} != a_{2t+2},
F(a,b) = prod_j [a_j != b_j].  For any psi, mu_K >= psi^T Y psi / psi^T psi and
mu_K^{1/(2K)} -> W.

psi(a) = l^T prod_t A_{(a_{2t}, a_{2t+1})} r with entrywise nonnegative D x D
matrices A_s, s ranging over the 6 ordered pairs of distinct colours.  Then
  psi^T psi      ~ rho(E_den)^{K/2},  E_den(X)   = sum_s A_s X A_s^T,
  psi^T Y psi    ~ rho(E_num)^{K/2},  E_num(X)_c = sum_{c'} sum_{b0 != c} B_{b0 c'} X_{c'} B_{b0 c'}^T,
  B_{(b0,b1)}    = sum over s = (a0,a1) with a0 != b0, a1 != b1 of A_s,
and with nonnegative matrices and positive boundary vectors the growth rates are
exactly the Perron roots, so
  W >= (rho(E_num) / rho(E_den))^{1/4}.
This script optimises A (A = exp(P)) by gradient ascent; certification of the two
Perron roots is done separately (hc3_mps_certify.py).
"""
import itertools, sys
import numpy as np

S = [(a, b) for a in range(3) for b in range(3) if a != b]                      # 6 dimer states
PAIRS = [(b0, b1) for b0 in range(3) for b1 in range(3)]                        # 9
# compat[s][p] = 1 if a0 != b0 and a1 != b1
COMPAT = np.array([[1.0 if (s[0] != p[0] and s[1] != p[1]) else 0.0 for p in PAIRS] for s in S])

def perron(apply, applyT, shape, iters=3000, tol=1e-14, x0=None):
    x = np.ones(shape) if x0 is None else x0.copy()
    lam = 0
    for _ in range(iters):
        y = apply(x)
        lam_new = y.sum() / x.sum()
        x = y / np.abs(y).max()
        if abs(lam_new - lam) < tol * lam_new:
            lam = lam_new
            break
        lam = lam_new
    return lam, x

def den_maps(A):
    def ap(X):
        return np.einsum("sij,jk,slk->il", A, X, A)
    def apT(U):
        return np.einsum("sji,jk,skl->il", A, U, A)
    return ap, apT

def num_maps(A):
    B = np.einsum("sp,sij->pij", COMPAT, A).reshape(3, 3, *A.shape[1:])        # B[b0,b1]
    def ap(X):  # X[c'] -> Y[c]
        out = np.zeros_like(X)
        for c in range(3):
            for cp in range(3):
                for b0 in range(3):
                    if b0 != c:
                        out[c] += B[b0, cp] @ X[cp] @ B[b0, cp].T
        return out
    def apT(U):  # adjoint: U[c] -> V[c']
        out = np.zeros_like(U)
        for c in range(3):
            for cp in range(3):
                for b0 in range(3):
                    if b0 != c:
                        out[cp] += B[b0, cp].T @ U[c] @ B[b0, cp]
        return out
    return B, ap, apT

def value_and_grad(P, warm):
    A = np.exp(P)
    D = A.shape[1]
    ap, apT = den_maps(A)
    rd, R = perron(ap, apT, (D, D), x0=warm.get("R"))
    _, U = perron(apT, ap, (D, D), x0=warm.get("U"))
    Nd = np.sum(U * R)
    gA = (np.einsum("ij,sjk,lk->sil", U, A, R) + np.einsum("ji,sjk,kl->sil", U, A, R)) / Nd
    gA_den = gA / rd
    B, ap2, apT2 = num_maps(A)
    rn, R2 = perron(ap2, apT2, (3, D, D), x0=warm.get("R2"))
    _, U2 = perron(apT2, ap2, (3, D, D), x0=warm.get("U2"))
    N2 = np.sum(U2 * R2)
    gB = np.zeros_like(B)
    for c in range(3):
        for cp in range(3):
            for b0 in range(3):
                if b0 != c:
                    Bm = B[b0, cp]
                    gB[b0, cp] += U2[c] @ Bm @ R2[cp].T + U2[c].T @ Bm @ R2[cp]
    gB /= N2
    gA_num = np.einsum("sp,pij->sij", COMPAT, gB.reshape(9, D, D)) / rn
    warm.update(R=R, U=U, R2=R2, U2=U2)
    f = np.log(rn) - np.log(rd)
    g = (gA_num - gA_den) * A
    return f, g, rn, rd

def optimise(D, steps=2000, lr=0.05, seed=0, P0=None, verbose=True):
    rng = np.random.default_rng(seed)
    P = rng.normal(0, 0.5, (6, D, D)) if P0 is None else P0
    m = np.zeros_like(P); v = np.zeros_like(P)
    warm = {}
    best = (-np.inf, None)
    for t in range(1, steps + 1):
        f, g, rn, rd = value_and_grad(P, warm)
        if f > best[0]:
            best = (f, P.copy())
        m = 0.9 * m + 0.1 * g
        v = 0.999 * v + 0.001 * g * g
        P = P + lr * (m / (1 - 0.9 ** t)) / (np.sqrt(v / (1 - 0.999 ** t)) + 1e-12)
        P -= P.max()  # overall scale is irrelevant
        if verbose and (t % 100 == 0 or t == 1):
            print(f"D={D} step {t}: W >= {np.exp(f / 4):.12f}", flush=True)
    return best

if __name__ == "__main__":
    for D in [int(a) for a in sys.argv[1:]] or [1, 2, 4]:
        f, P = optimise(D)
        print(f"D={D}: best W >= {np.exp(f / 4):.12f}")
        np.save(f"results/hc3/mps/P_D{D}.npy", P)
