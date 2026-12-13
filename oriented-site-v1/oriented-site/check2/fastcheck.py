"""Independent checker (check2) for the dominating right-edge chain certificates.

Rigorous two-sided bounds on  D(s) = E_s[dr + h(s')] - h(s)  for every state s,
using int64 fixed point with denominator 2^S and directed rounding
(ceil for the upper bound, floor for the lower bound).  See REPORT.md.

Algorithm
  G(M) := sum_{t subset M} p^|t| (1-p)^(|M|-|t|) h(t)   (masked product expectation)
          computed by k-1 passes  F(x|bit) <- (1-p) F(x) + p F(x|bit).
  R_j  := E[ -2(J-j) + h(s') | J >= j ]  (backward in j)
          R_j = q_j G(M_j) + (1-q_j)(R_{j+1} - 2),
          R_j = R* := G(full) - 2(1-p)/p  for j >= k  (exact geometric tail; q_j = p there),
  E_s[dr + h(s')] = 1 + R_0.
"""
import sys, time, hashlib
import numpy as np


def masks(k):
    """Return (Dv) for all states: bit j of Dv is [q_j > 0] (j = 0..2k)."""
    n = k - 1
    s = np.arange(1 << n, dtype=np.uint64)
    hi = np.uint64(((1 << (2 * k + 2)) - 1) & ~((1 << k) - 1))  # b_i = 1 for i >= k
    W = np.uint64(1) | (s << np.uint64(1)) | hi                  # bit i = b_i
    Dv = W | (W << np.uint64(1))                                 # bit j = b_j | b_{j-1}, b_{-1}=0
    return Dv


def _div(t, N, up):
    # exact ceil / floor of t / N for int64 arrays (N > 0)
    return -((-t) // N) if up else t // N


def bound(H, k, a, m, sc, e, up=True, Dv=None, verbose=False):
    """Return int64 array B with B[s] / 2^(sc+e) an upper (up=True) or lower bound of D(s)."""
    N = 1 << m
    b = N - a
    assert 0 < a < N
    n = k - 1
    size = 1 << n
    assert H.shape == (size,)
    S = sc + e
    LIM = 1 << (62 - m)          # |x| < LIM  ==>  a*x + b*y cannot overflow int64
    Hs = H.astype(np.int64) << e
    G = Hs.copy()
    for i in range(n):
        v = G.reshape(-1, 2, 1 << i)
        off = v[:, 0, :]
        on = v[:, 1, :]
        assert np.abs(off).max() < LIM and np.abs(on).max() < LIM
        on[:] = _div(b * off + a * on, N, up)
    if Dv is None:
        Dv = masks(k)
    two = np.int64(2) << np.int64(S)
    # R* = G(full) - 2 b / a   (round the subtracted positive constant the safe way)
    c = (2 * b) << S
    tailconst = c // a if up else -((-c) // a)
    Rstar = int(G[size - 1]) - tailconst
    R = np.full(size, Rstar, dtype=np.int64)
    maskn = np.uint64(size - 1)
    for j in range(k - 1, -1, -1):
        qj = ((Dv >> np.uint64(j)) & np.uint64(1)).astype(bool)
        Mj = ((Dv >> np.uint64(j + 1)) & maskn).astype(np.int64)
        Gm = G[Mj]
        Rm2 = R - two
        assert np.abs(Rm2).max() < LIM
        comb = _div(a * Gm + b * Rm2, N, up)
        R = np.where(qj, comb, Rm2)
        del Gm, Mj, qj, Rm2, comb
    D = (np.int64(1) << np.int64(S)) + R - Hs
    return D


def check_file(path, e=None):
    t0 = time.time()
    raw = open(path, 'rb').read()
    sha = hashlib.sha256(raw).hexdigest()
    d = np.load(path)
    H = d['H']; k = int(d['k']); a = int(d['a']); m = int(d['m']); sc = int(d['scale_bits'])
    assert H.dtype == np.int32 and H.shape == (1 << (k - 1),)
    if e is None:
        e = 38 - sc   # S = 38 bits; overflow is asserted at run time
    Dv = masks(k)
    Dup = bound(H, k, a, m, sc, e, up=True, Dv=Dv)
    S = sc + e
    iup = int(Dup.argmax()); mup = int(Dup[iup])
    del Dup
    Dlo = bound(H, k, a, m, sc, e, up=False, Dv=Dv)
    mlo = int(Dlo.max())
    ilo = int(Dlo.argmax())
    del Dlo
    dt = time.time() - t0
    res = dict(file=path, sha256=sha, k=k, a=a, m=m, p=a / 2 ** m, scale_bits=sc, S=S,
               max_up_int=mup, max_lo_int=mlo, max_up=mup / 2 ** S, max_lo=mlo / 2 ** S,
               argmax_up=iup, argmax_lo=ilo, PASS=(mup < 0), seconds=dt)
    return res


if __name__ == '__main__':
    for p in sys.argv[1:]:
        r = check_file(p)
        print(r, flush=True)
