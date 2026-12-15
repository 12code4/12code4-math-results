#!/usr/bin/env python3
"""Referee 284-B-R: independent implementation of the ask game (Lemma ASK, note section 1), written from
the statement only.  A state is a multiset of contents c_i (one per distinct window point t_i, c_i | t_i).
  R(c)  = part of N = prod A not yet supplied by prod c_i  (R = N, then R /= gcd(R, c_i) for each i).
  infeasible(c): some g >= 2 divides k contents with k > floor(M/g) + 1.
  win(c, b): R(c) = 1, or b >= 1 and some d | R(c), 2 <= d <= M, K = floor(M/d), W = #{i : d | c_i} < K with
     (i)  c + [d] infeasible or win(c + [d], b - 1), and
     (ii) for every U of size K - W among the indices not in W: c with c_i -> lcm(c_i, d) (i in U)
          infeasible or win(that, b).   ((ii) is vacuous when fewer than K - W such indices exist.)
Usage: askref.py T [node_limit] < lines  (lines: "a1 .. an", "U a1 .. an" or "L M a1 .. an"; M = max A is
recomputed and must match).  Output per line: OK / NO / LIMIT, nodes, the set.  T = 0 prints the least T <= 20
with a win ("V t"), or "V >20"."""
import sys
from math import gcd
from itertools import combinations
sys.setrecursionlimit(10000)

def primes_of(x):
    ps, q = [], 2
    while q * q <= x:
        if x % q == 0:
            ps.append(q)
            while x % q == 0: x //= q
        q += 1
    if x > 1: ps.append(x)
    return ps

class Limit(Exception): pass

class Game:
    def __init__(self, A, limit):
        self.M = max(A); self.N = 1
        for a in A: self.N *= a
        self.P = sorted({p for a in A for p in primes_of(a)})
        self.limit = limit; self.nodes = 0
        self.won = {}    # state -> least b known winning
        self.lost = {}   # state -> largest b known losing

    def resid(self, st):
        R = self.N
        for c in st: R //= gcd(R, c)
        return R

    def infeasible(self, st):
        M = self.M
        gs = {}
        for c in st:                      # all gcds of nonempty sub-multisets
            new = {c: 1}
            for g in gs: new[gcd(g, c)] = 1
            for g in new: gs[g] = 1
        for g in gs:
            if g >= 2 and sum(1 for c in st if c % g == 0) > M // g + 1: return True
        return False

    def divisors_le(self, R):
        ds = [1]
        for p in self.P:
            if R % p: continue
            e = 0; r = R
            while r % p == 0: r //= p; e += 1
            nd = []
            for d in ds:
                x = d
                for _ in range(e):
                    x *= p
                    if x > self.M: break
                    nd.append(x)
            ds += nd
        return [d for d in ds if d >= 2]

    def win(self, st, b):
        if self.resid(st) == 1: return True
        if b <= 0: return False
        if self.won.get(st, 99) <= b: return True
        if self.lost.get(st, -1) >= b: return False
        self.nodes += 1
        if self.nodes > self.limit: raise Limit
        M = self.M; R = self.resid(st)
        moves = []
        for d in self.divisors_le(R):
            K = M // d
            W = [i for i, c in enumerate(st) if c % d == 0]
            if len(W) >= K: continue
            moves.append((K - len(W), -d, d, K, W))
        moves.sort()
        res = False
        for _, _, d, K, W in moves:
            s1 = tuple(sorted(st + (d,)))
            if not (self.infeasible(s1) or self.win(s1, b - 1)): continue
            others = [i for i in range(len(st)) if i not in W]
            ok = True
            for U in combinations(others, K - len(W)):
                l = list(st)
                for i in U: l[i] = l[i] * d // gcd(l[i], d)
                s2 = tuple(sorted(l))
                if not (self.infeasible(s2) or self.win(s2, b)): ok = False; break
            if ok: res = True; break
        if res: self.won[st] = min(self.won.get(st, 99), b)
        else: self.lost[st] = max(self.lost.get(st, -1), b)
        return res

def main():
    T = int(sys.argv[1]); limit = int(sys.argv[2]) if len(sys.argv) > 2 else 2000000
    for line in sys.stdin:
        tok = line.split()
        if not tok or tok[0].startswith('#'): continue
        Mgiven = None
        if tok[0] == 'U': tok = tok[1:]
        elif tok[0] == 'L': Mgiven = int(tok[1]); tok = tok[2:]
        A = [int(t) for t in tok]          # int() rejects malformed tokens
        if Mgiven is not None and Mgiven != max(A): print("ERR M", line.strip()); continue
        g = Game(A, limit)
        s = " ".join(map(str, A))
        try:
            if T > 0:
                print(("OK" if g.win((), T) else "NO"), g.nodes, s)
            else:
                v = next((t for t in range(1, 21) if g.win((), t)), None)
                print("V", v if v else ">20", g.nodes, s)
        except Limit:
            print("LIMIT", g.nodes, s)
        sys.stdout.flush()

if __name__ == "__main__":
    main()
