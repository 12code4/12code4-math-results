#!/usr/bin/env python3
"""askgame_claude.py -- "ask game" certificate for h(A, I) <= T on every window I of length M.
Claude, 2026-12-14 (parallel two-band session).  Own code; no third-party code.

Soundness (Lemma ASK, notes/two-band-askgame-claude-2026-12-14.md):
 A state is a list of contents c_1..c_m (positive integers): it stands for m DISTINCT points
 t_1..t_m of the window with c_i | t_i.  For any d <= M, with K = floor(M/d) >= 1, in any window:
   (i)  some multiple of d in I is not among t_1..t_m          -> new state  c + [d]   (one more point), or
   (ii) all multiples of d in I (at least K) are among the t_i -> some K-subset U of the points, containing
        no restriction otherwise, consists of multiples of d   -> new state with c_i := lcm(c_i, d), i in U.
 In (ii) U may be taken to contain as many already-known multiples of d as possible; states violating
 "at most floor(M/g)+1 points of I are multiples of g" (checked for the gcd g of every subset of contents) cannot occur.
 win(state, b) = True proves: every window consistent with the state has a cover with <= m + b points.
"""
import sys
from math import gcd
from itertools import combinations
from functools import lru_cache

sys.setrecursionlimit(100000)

def lcm(a, b): return a // gcd(a, b) * b

class Game:
    def __init__(self, A, M=None, node_limit=2_000_000):
        self.A = sorted(A)
        self.M = M if M else max(A)
        self.N = 1
        for a in A: self.N *= a
        self.memo = {}
        self.nodes = 0
        self.node_limit = node_limit
        self.divs_cache = {}

    def residual(self, state):
        """R = prod_p p^max(0, e_p(N) - sum v_p(c_i)) computed with gcds only."""
        R = self.N
        for c in state:
            R //= gcd(R, c)
        return R

    def feasible(self, state):
        """any k points with a common divisor g need k <= floor(M/g) + 1 (all k checked)."""
        M = self.M
        n = len(state)
        def rec(start, g, cnt):
            if g > M:
                if cnt >= 2: return False
            else:
                cap = M // g + 1
                if cnt > cap: return False
                if cap >= n: return True
            for k in range(start, n):
                h = gcd(g, state[k])
                if h == 1: continue
                if not rec(k + 1, h, cnt + 1): return False
            return True
        for i in range(n):
            if not rec(i + 1, state[i], 1): return False
        return True

    def divisors_le(self, R):
        """all divisors d of R with 2 <= d <= M."""
        if R in self.divs_cache: return self.divs_cache[R]
        M = self.M
        ds = [1]
        r = R
        p = 2
        fac = []
        while p * p <= r:
            if r % p == 0:
                e = 0
                while r % p == 0: r //= p; e += 1
                fac.append((p, e))
            p += 1 if p == 2 else 2
        if r > 1: fac.append((r, 1))
        for p, e in fac:
            new = []
            for d in ds:
                x = d
                for _ in range(e):
                    x *= p
                    if x > M: break
                    new.append(x)
            ds += new
        ds = [d for d in ds if d > 1]
        self.divs_cache[R] = ds
        return ds

    def moves(self, state, R):
        M = self.M
        m = len(state)
        ds = self.divisors_le(R)
        dset = set(ds)
        # keep d maximal within its floor class (no proper multiple d' | R with the same floor(M/d'))
        byfloor = {}
        for d in ds: byfloor.setdefault(M // d, []).append(d)
        out = []
        for k, lst in byfloor.items():
            lst.sort(reverse=True)
            keep = []
            for d in lst:
                if any(e % d == 0 for e in keep): continue
                keep.append(d)
            if k > m:
                # guaranteed new point: only the classes matter through content; keep maximal ones
                out += [(0, -d, d) for d in keep]
            else:
                out += [(1, -d, d) for d in keep]
        # among guaranteed-new moves keep those maximal under divisibility overall
        safe = sorted([d for t, _, d in out if t == 0], reverse=True)
        keep = []
        for d in safe:
            if any(e % d == 0 for e in keep): continue
            keep.append(d)
        risky = sorted([d for t, _, d in out if t == 1], reverse=True)
        return keep, risky

    def win(self, state, b):
        """state: sorted tuple of contents; b: points still allowed."""
        R = self.residual(state)
        if R == 1: return True
        if b <= 0: return False
        key = state
        lo, hi = self.memo.get(key, (0, 99))   # lo: largest b known to fail; hi: smallest b known to win
        if b >= hi: return True
        if b <= lo: return False
        self.nodes += 1
        if self.nodes > self.node_limit: raise TimeoutError
        M = self.M
        m = len(state)
        safe, risky = self.moves(state, R)
        res = False
        # risky moves first (they are the ones that may gain a free upgrade), largest d first
        for d in risky + safe:
            K = M // d
            W = [i for i in range(m) if state[i] % d == 0]
            if len(W) >= K:      # no information to gain
                continue
            ok = True
            # (ii) branches
            if m >= K:
                others = [i for i in range(m) if state[i] % d != 0]
                need = K - len(W)
                seen = set()
                for U in combinations(others, need):
                    ns = list(state)
                    for i in U: ns[i] = lcm(ns[i], d)
                    ns = tuple(sorted(ns))
                    if ns in seen: continue
                    seen.add(ns)
                    if not self.feasible(ns): continue
                    if not self.win(ns, b):
                        ok = False; break
            if not ok: continue
            # (i) branch
            ns = tuple(sorted(state + (d,)))
            if self.feasible(ns) and not self.win(ns, b - 1):
                continue
            res = True
            break
        lo, hi = self.memo.get(key, (0, 99))
        if res: self.memo[key] = (lo, min(hi, b))
        else: self.memo[key] = (max(lo, b), hi)
        return res

def main():
    T = int(sys.argv[1])
    limit = int(sys.argv[2]) if len(sys.argv) > 2 else 2_000_000
    nok = nfail = nto = 0
    for line in sys.stdin:
        w = line.split()
        if not w or w[0].startswith('#'): continue
        if w[0] == 'L': w = w[2:]            # stage-1 leaf line "L M a1 .. a9"
        elif not w[0].isdigit(): w = w[1:]   # "U a1 .. a9"
        if len(set(w)) != len(w): raise SystemExit('repeated element in: ' + line)
        A = [int(x) for x in w]
        g = Game(A, node_limit=limit)
        try:
            r = g.win((), T)
            tag = 'OK' if r else 'NO'
        except TimeoutError:
            tag = 'TIMEOUT'
        if tag == 'OK': nok += 1
        elif tag == 'NO': nfail += 1
        else: nto += 1
        print(tag, g.nodes, ' '.join(map(str, sorted(A))), flush=True)
    print(f'# T={T} ok={nok} no={nfail} timeout={nto}')

if __name__ == '__main__':
    main()
