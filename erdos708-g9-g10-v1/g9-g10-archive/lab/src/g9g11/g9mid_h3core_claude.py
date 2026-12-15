"""Erdos #708: data test of the core inequality of Lemma H3 (2026-12-13, Claude).

Core (H3*): if S is a k-set with max S = M, b in S, p prime, p > G_{k-1}, p | b and p divides no
other element of S, then max-window h(S) <= G_{k-1} + 1, where G_{k-1} is any valid bound for
(k-1)-sets with max <= M.  (Proof in mid-search/NOTES.txt: g_S(b) | b / p^{v_p(b)} <= M/p, so
kappa(g_S(b); G_{k-1}) <= 1, then Lemma ZK-gcd.)  Here G_{k-1} = brute-force maximum over all
(k-1)-sets with max <= Mmax, read from the maxh files of g9small_brute_claude.py.

usage: python3 -I g9mid_h3core_claude.py BRUTEDIR kmax
"""
import sys
d, kmax = sys.argv[1], int(sys.argv[2])

def primes_of(x):
    r, p = set(), 2
    while p * p <= x:
        while x % p == 0: r.add(p); x //= p
        p += 1
    if x > 1: r.add(x)
    return r

G = {}
for k in range(1, kmax + 1):
    G[k] = max(int(l.split()[1]) for l in open(f"{d}/maxh_k{k}.txt"))
print("G table", [G[k] for k in range(1, kmax + 1)])
for k in range(2, kmax + 1):
    tested = bad = 0
    for l in open(f"{d}/maxh_k{k}.txt"):
        t = list(map(int, l.split())); h, S = t[1], t[2:]
        P = {}
        for a in S:
            for p in primes_of(a): P[p] = P.get(p, 0) + 1
        for p, c in P.items():
            if c == 1 and p > G[k - 1]:
                tested += 1
                if h > G[k - 1] + 1: bad += 1; print("H3CORE FAIL", k, S, p, h)
    print(f"k={k}: G_(k-1)={G[k-1]} (set, p) pairs tested={tested} violations={bad}")
