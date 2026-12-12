"""Exact "max over all windows of h_cap <= T?" by branch and bound over per-prime residues.

Model (Entry 35 / g7-period-reduction-opus.md §1, refereed): for A with max M, e_p = v_p(prod A),
c_p = min(e_p, floor(log_p M) + 1), s_p(x) = min(v_p(x), c_p) (x = 0 mod p^c_p -> c_p), and
h_cap(t) = min |K|, K subset of [0, M), sum_{k in K} s_p(t + k) >= e_p for all p.
Facts: h(A, I_t) <= h_cap(t); h_cap depends on t mod Pi only; every class occurs (CRT).
Lemma R (refereed): max_t h_cap = max over families of pointwise-minimal per-prime patterns.

Branch and bound (Lemma BB of the note): assign the patterns of the primes one at a time.  At a
node where the primes in P_a are assigned, for ANY completion
    h_cap <= |C| + sum_{p not in P_a} m_p(e_p; M),
where C is any cover of the assigned demands from the window and m_p is the top-valuation count of
Theorem TV (any window of length M has, level by level, at least as many multiples of p^j as
[1, M]).  If this is <= T the whole subtree is certified.  At a leaf the bound is h_cap itself.
Returns (True, nodes) if max_t h_cap <= T, else (False, (t, h)) with an explicit window start t
(mod Pi) whose capped cover number exceeds T.
"""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from g7f_core import plist, top_vals


def demand(A):
    e = {}
    for a in A:
        for p in plist(a):
            e[p] = e.get(p, 0) + 1
    return e


def flog(p, M):
    j = 0
    while p ** (j + 1) <= M:
        j += 1
    return j


def vcap(x, p, c):
    """s_p for residue x mod p^c (x == 0 -> c)."""
    if x == 0:
        return c
    v = 0
    while x % p == 0 and v < c:
        x //= p
        v += 1
    return v


_MINPAT = {}


def min_patterns(M, p, c):
    """pointwise-minimal capped p-patterns over residues r mod p^c; list of (r, pattern).
    Dominance P' <= P forces supp(P') subset of supp(P); supports are the classes -r mod p
    (non-empty since p <= M), so only residues with equal r mod p can be comparable."""
    key = (M, p, c)
    if key in _MINPAT:
        return _MINPAT[key]
    import numpy as np
    q = p ** c
    out = []
    for r0 in range(p):
        rs = list(range(r0, q, p))
        arr = np.array([[vcap((r + k) % q, p, c) for k in range(M)] for r in rs], dtype=np.int8)
        # dedupe identical patterns
        uniq, idx = np.unique(arr, axis=0, return_index=True)
        G = len(uniq)
        le = (uniq[:, None, :] <= uniq[None, :, :]).all(axis=2)   # le[j, i]: pattern j <= pattern i
        np.fill_diagonal(le, False)
        dominated = le.any(axis=0)
        for i in range(G):
            if not dominated[i]:
                out.append((rs[idx[i]], tuple(int(x) for x in uniq[i])))
    _MINPAT[key] = out
    return out


def m_p(M, p, e):
    acc = top_vals(M, p)
    i = 0
    while acc[i] < e:
        i += 1
    return i + 1


def cover_le(dem, cols, budget):
    """is there K with |K| <= budget covering demands dem (list) using column vectors cols
    (dict pos -> tuple)?  Returns a witness list or None."""
    dem = list(dem)
    if all(d <= 0 for d in dem):
        return []
    if budget <= 0:
        return None
    n = len(dem)
    items = list(cols.items())

    def rec(rem, used, budget):
        # choose the unsatisfied coordinate with fewest helpful positions
        best_i = -1
        best_list = None
        lb = 0
        for i in range(n):
            if rem[i] > 0:
                lst = [(pos, v) for pos, v in items if v[i] > 0 and pos not in used]
                if not lst:
                    return None
                mx = max(v[i] for _, v in lst)
                need = -(-rem[i] // mx)
                if need > lb:
                    lb = need
                if best_list is None or len(lst) < len(best_list):
                    best_i, best_list = i, lst
        if best_list is None:
            return []
        if lb > budget:
            return None
        best_list.sort(key=lambda pv: -sum(min(a, b) for a, b in zip(pv[1], rem) if b > 0))
        for pos, v in best_list:
            nrem = [r - x for r, x in zip(rem, v)]
            used.add(pos)
            w = rec(nrem, used, budget - 1)
            used.discard(pos)
            if w is not None:
                return [pos] + w
        return None
    return rec(dem, set(), budget)


class WindowBB:
    def __init__(self, A):
        self.A = tuple(sorted(A))
        self.M = M = self.A[-1]
        e = demand(A)
        self.primes = sorted(e)
        self.e = e
        self.c = {p: min(e[p], flog(p, M) + 1) for p in self.primes}
        self.mp = {p: m_p(M, p, e[p]) for p in self.primes}
        self.pats = {p: min_patterns(M, p, self.c[p]) for p in self.primes}
        # order: largest m_p first, then larger p
        self.order = sorted(self.primes, key=lambda p: (-self.mp[p], -p))
        self.nodes = 0

    def tv(self):
        return sum(self.mp.values())

    def check(self, T, node_cap=None):
        """True if max_t h_cap <= T (certified). Else returns (False, t, h_cap_lower) where t is a
        window start (CRT residue) with h_cap(t) > T."""
        M = self.M
        order = self.order
        rest_suffix = [0] * (len(order) + 1)
        for i in range(len(order) - 1, -1, -1):
            rest_suffix[i] = rest_suffix[i + 1] + self.mp[order[i]]
        assigned = []   # list of (p, r, pattern)
        self.nodes = 0

        def node(i):
            self.nodes += 1
            if node_cap is not None and self.nodes > node_cap:
                raise TimeoutError
            rest = rest_suffix[i]
            if rest <= T:
                # cover of assigned primes needs <= T - rest
                budget = T - rest
                if i == 0:
                    return None
                cols = {}
                for k in range(M):
                    v = tuple(pt[k] for (_, _, pt) in assigned)
                    if any(v):
                        cols[k] = v
                dem = [self.e[p] for (p, _, _) in assigned]
                if cover_le(dem, cols, budget) is not None:
                    return None
            if i == len(order):
                return list(assigned)       # full assignment with h_cap > T
            p = order[i]
            for r, pt in self.pats[p]:
                assigned.append((p, r, pt))
                bad = node(i + 1)
                assigned.pop()
                if bad is not None:
                    return bad
            return None

        bad = node(0)
        if bad is None:
            return True
        # CRT lift
        t, mod = 0, 1
        for p, r, _ in bad:
            q = p ** self.c[p]
            k = ((r - t) * pow(mod, -1, q)) % q
            t += mod * k
            mod *= q
        return (False, t % mod, mod)

    def hcap_at(self, t):
        """h_cap at window start t (any integer), by the same cover routine (exact min)."""
        M = self.M
        cols = {}
        for k in range(M):
            v = tuple(vcap((t + k) % self.primes_pow(p), p, self.c[p]) for p in self.primes)
            if any(v):
                cols[k] = v
        dem = [self.e[p] for p in self.primes]
        b = 0
        while cover_le(dem, cols, b) is None:
            b += 1
        return b

    def primes_pow(self, p):
        return p ** self.c[p]

    def max_hcap(self, lo=1):
        """exact max over windows of h_cap (smallest T certified)."""
        T = lo
        while True:
            r = self.check(T)
            if r is True:
                return T
            T += 1
