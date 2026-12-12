# Referee (Claude, 2026-12-05), band050 item 1: independent exact max TV over gap-smooth n-sets with max A = M.
# Written from the definitions only (paper/dense-range Def. W', Lemma GS statement not used as a filter; Entry 22's TV).
# No import of any project module.
#   GS(M; r) = { 2 <= d <= M : d is NOT W'-packable at (r, 2) }, where d is W'-packable at (r, 2) iff
#   d | x*y with at most two pieces; a piece is a prime (any) or a composite q, and the composites sorted
#   decreasingly satisfy floor(M/q_(1)) >= r+1, floor(M/q_(2)) >= r+2.  WLOG pieces divide d (d | q1 q2 => d = d1 d2,
#   d_i | q_i, and replacing q_i by d_i only lowers each sorted value; a piece that becomes 1 is dropped, one that
#   becomes prime is a prime piece).
#   TV(A) = sum_p m_p(e_p; M), m_p(e) = least m such that the m largest p-adic valuations of 1..M sum to >= e.
# Method: plain DP over full demand vectors (all primes <= M dividing some element), no merging, plus a direct
# re-evaluation of the witness subset.  usage: tv_ref.py n Mlo Mhi
import sys, itertools

def factor(d):
    f = {}; p = 2
    while p * p <= d:
        while d % p == 0: f[p] = f.get(p, 0) + 1; d //= p
        p += 1
    if d > 1: f[d] = f.get(d, 0) + 1
    return f

def Omega(d): return sum(factor(d).values())

def piece_ok_pair(x, y, M, r):
    pieces = [z for z in (x, y) if z > 1]
    comps = sorted([z for z in pieces if Omega(z) >= 2], reverse=True)
    for i, q in enumerate(comps, 1):
        if M // q < r + i: return False
    return True

def packable(d, M, r):
    for x in range(1, d + 1):
        if d % x == 0 and piece_ok_pair(x, d // x, M, r): return True
    return False

def GS(M, r): return [d for d in range(2, M + 1) if not packable(d, M, r)]

def mp_table(p, M):
    vals = []
    for t in range(1, M + 1):
        v = 0
        while t % p == 0: t //= p; v += 1
        if v: vals.append(v)
    vals.sort(reverse=True)
    pref = [0]
    for v in vals: pref.append(pref[-1] + v)
    return pref          # m_p(e) = least m with pref[m] >= e

def m_p(pref, e):
    if e <= 0: return 0
    for m, s in enumerate(pref):
        if s >= e: return m
    raise ValueError('demand exceeds [1,M] total')

def TV(A, M):
    e = {}
    for a in A:
        for p, k in factor(a).items(): e[p] = e.get(p, 0) + k
    return sum(m_p(mp_table(p, M), k) for p, k in e.items()), e

def maxTV(n, M):
    r = 2 * n - 2
    G = GS(M, r)
    if M not in G or len(G) < n: return None, G
    ps = sorted({p for d in G for p in factor(d)})
    pref = {p: mp_table(p, M) for p in ps}
    idx = {p: i for i, p in enumerate(ps)}
    def vec(d):
        v = [0] * len(ps)
        for p, k in factor(d).items(): v[idx[p]] += k
        return tuple(v)
    others = [d for d in G if d != M]
    # layers[k] : dict vector -> one witness tuple of chosen 'others' indices (k of them)
    layers = [dict() for _ in range(n)]
    layers[0][vec(M)] = ()
    for i, d in enumerate(others):
        vd = vec(d)
        for k in range(n - 1, 0, -1):
            src, dst = layers[k - 1], layers[k]
            for s, w in src.items():
                t = tuple(a + b for a, b in zip(s, vd))
                if t not in dst: dst[t] = w + (i,)
    best, arg = -1, None
    for s, w in layers[n - 1].items():
        T = sum(m_p(pref[p], s[idx[p]]) for p in ps)
        if T > best: best, arg = T, w
    A = [M] + [others[i] for i in arg]
    T2, e = TV(A, M)
    assert T2 == best and len(set(A)) == n and max(A) == M
    return (best, len(G), len(layers[n - 1]), sorted(A), dict(sorted(e.items()))), G

if __name__ == '__main__':
    n, lo, hi = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
    for M in range(lo, hi + 1):
        res, G = maxTV(n, M)
        if res is None:
            print('n=%d M=%d infeasible: M in GS %s, |GS|=%d' % (n, M, M in G, len(G)), flush=True)
        else:
            best, g, ns, A, e = res
            print('n=%d M=%d |GS|=%d states=%d maxTV=%d (2n-2=%d) witness=%s demand=%s' % (n, M, g, ns, best, 2*n-2, A, e), flush=True)
