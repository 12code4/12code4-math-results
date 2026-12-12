# hall19: GS(M; 2n-2) with a numpy prefilter, then the lab's own gscore.is_gs on the survivors (so membership is
# decided by the lab's definition; the prefilter only drops d that is_gs rejects anyway:
#   r-smooth, Omega(d) >= 3, M // d < r + 1, and M // (d / p) < r + 1 for the largest prime p | d).
import os, sys
import numpy as np
from common import ROOT
sys.path.insert(0, os.path.join(ROOT, 'src', 'hall_dec3'))
import gscore
_N = 0; LPF = OM = None
def tables(N):
    global _N, LPF, OM
    if N <= _N: return
    lpf = np.zeros(N + 1, dtype=np.int64); om = np.zeros(N + 1, dtype=np.int16)
    sieve = np.ones(N + 1, dtype=bool); sieve[:2] = False
    for p in range(2, int(N ** 0.5) + 1):
        if sieve[p]: sieve[p * p::p] = False
    for p in np.nonzero(sieve)[0]:
        p = int(p); lpf[p::p] = p
        q = p
        while q <= N: om[q::q] += 1; q *= p
    _N, LPF, OM = N, lpf, om
_PS = {}
def gs(n, M):
    r = 2 * n - 2; tables(M)
    lo = M // (r + 1) + 1
    d = np.arange(lo, M + 1, dtype=np.int64)
    L = LPF[lo:M + 1]; O = OM[lo:M + 1]
    keep = (L <= r) & (O >= 3) & ((M // (d // np.maximum(L, 1))) < r + 1)
    if r not in _PS: _PS[r] = gscore.primes_upto(max(r, 2))
    ps = _PS[r]
    return [int(x) for x in d[keep] if gscore.is_gs(int(x), M, r, ps)]
def pieces(n, M, a, ps):
    """canonical pieces (beta, c): beta = least divisor d of a with 2n d > M; hard pieces are those > tau."""
    b = min(x for x in gscore.divisors(gscore.factor(a, ps)) if 2 * n * x > M)
    return b, a // b
