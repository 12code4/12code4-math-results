"""Dominating right-edge chain for oriented SITE percolation on Z^2 (lower bound on p_c).

Model: sites (x,t), x+t even; site open w.p. p; (x,t) -> (x+-1,t+1).
Process from the half-line: xi_{t+1} = { y : (y,t+1) open and (y-1 in xi_t or y+1 in xi_t) }.
Right edge r_t = max xi_t.  Window: b_i = [r_t - 2i in xi_t], i = 0..k-1 (b_0 = 1).
Dominating chain: every site left of the window (i >= k) is taken to be occupied.

One step.  New candidate sites y_j = r_t + 1 - 2j, j >= 0, with neighbours r_t+2-2j (= b_{j-1}, b_{-1}=0)
and r_t-2j (= b_j, b_j = 1 for j >= k).  c_j = open_j AND (b_{j-1} OR b_j): independent Bernoulli(q_j),
q_j = p * OR_j, OR_0 = 1 (b_0 = 1), OR_j = 1 for j >= k.  J = min{j : c_j = 1}; dr = 1 - 2J;
new window (c_J = 1, c_{J+1}, ..., c_{J+k-1}).

State index s: bit (i-1) = b_i, i = 1..k-1.

T h(s) = E_s[ dr + h(next) ].  If max_s (T h(s) - h(s)) <= -eps < 0 then the dominating edge has
limsup r_t / t <= -eps a.s., so p <= p_c (see JOURNAL Entry 2).
"""
import numpy as np
import sys, time
from fractions import Fraction


def or_masks(k):
    """W[s]: bit (j-1) = OR_j = b_{j-1} | b_j for j = 1..k-1 (b_0 = 1)."""
    n = 1 << (k - 1)
    s = np.arange(n, dtype=np.int64)
    b = s << 1 | 1          # bit i = b_i, i = 0..k-1
    orr = (b | (b >> 1)) & ((1 << k) - 1)   # bit i = b_i | b_{i+1}; want OR_j = b_{j-1}|b_j -> bit j-1
    return orr & (n - 1)    # bit (j-1) = b_{j-1}|b_j for j=1..k-1


def butterfly_float(h, k, p):
    G = h.copy()
    n = 1 << (k - 1)
    for i in range(k - 1):
        G = G.reshape(-1, 2, 1 << i)
        G[:, 1, :] = (1 - p) * G[:, 0, :] + p * G[:, 1, :]
        G = G.reshape(n)
    return G


def T_float(h, k, p, W):
    n = 1 << (k - 1)
    mask = n - 1
    G = butterfly_float(h, k, p)
    Wext = W | ~np.int64(mask)          # ones at j >= k
    A = np.full(n, 1 - 2 * k - 2 * (1 - p) / p + G[mask])
    for J in range(k - 1, -1, -1):
        z = (Wext >> J) & mask
        val = (1 - 2 * J) + G[z]
        if J == 0:
            A = p * val + (1 - p) * A
        else:
            orJ = (W >> (J - 1)) & 1
            A = np.where(orJ == 1, p * val + (1 - p) * A, A)
    return A


def solve(k, p, iters=4000, tol=1e-13, h0=None, verbose=False):
    W = or_masks(k)
    n = 1 << (k - 1)
    h = np.zeros(n) if h0 is None else h0.copy()
    g = None
    for it in range(iters):
        Th = T_float(h, k, p, W)
        d = Th - h
        gmax, gmin = d.max(), d.min()
        h = Th - Th[0]
        if verbose and it % 50 == 0:
            print(it, gmin, gmax, flush=True)
        if gmax - gmin < tol:
            break
    return h, gmin, gmax, it


def certify(h, k, a, m, scale_bits=30):
    """Rigorous check at p = a/2^m with integer arithmetic, all roundings upward.
    Returns (max over s of T h(s) - h(s)) as an upper bound, in units 2^-scale_bits (exact integers)."""
    n = 1 << (k - 1)
    mask = n - 1
    M = 1 << m
    S = 1 << scale_bits
    H = np.round(h * S).astype(np.int64)       # the certificate potential (any integers are fine)
    assert np.abs(H).max() < (1 << 45)
    # upward-rounded butterfly: G1 >= exact multilinear extension values
    G = H.copy()
    for i in range(k - 1):
        G = G.reshape(-1, 2, 1 << i)
        num = (M - a) * G[:, 0, :] + a * G[:, 1, :]
        G[:, 1, :] = -((-num) // M)            # ceil
        G = G.reshape(n)
    W = or_masks(k)
    Wext = W | ~np.int64(mask)
    # tail: 1 - 2k - 2(1-p)/p + G[all ones], (1-p)/p = (M-a)/a, round up
    tail_const = (1 - 2 * k) * S - 2 * ((M - a) * S // a) + G[mask]
    # -2*floor(x) >= -2*x ... we need upper bound of -2x: -2*floor(x) >= -2x. ok (floor -> upward for -2x)
    A = np.full(n, tail_const, dtype=np.int64)
    for J in range(k - 1, -1, -1):
        z = (Wext >> J) & mask
        val = (1 - 2 * J) * S + G[z]
        upd = a * val + (M - a) * A
        upd = -((-upd) // M)
        if J == 0:
            A = upd
        else:
            orJ = (W >> (J - 1)) & 1
            A = np.where(orJ == 1, upd, A)
    D = A - H
    return int(D.max()), H


if __name__ == "__main__":
    k = int(sys.argv[1]); p = float(sys.argv[2])
    t = time.time()
    h, gmin, gmax, it = solve(k, p, verbose=True)
    print(f"k={k} p={p} gain in [{gmin:.3e},{gmax:.3e}] iters={it} {time.time()-t:.1f}s")
