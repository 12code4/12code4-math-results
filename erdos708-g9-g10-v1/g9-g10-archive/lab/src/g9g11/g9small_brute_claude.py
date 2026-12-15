"""Erdos #708, validation of g9small_search_claude.c by brute force (2026-12-13, Claude).

Step 1 (exact data): for every k <= n, every M in [2, Mmax] and every k-set S of [2, M] with
max S = M, compute the exact max over windows of h(S, I) with /tmp/hexact max (one call per
distinct demand vector (M, e); h depends only on (M, e)).  Writes
    <out>/maxh_k<k>.txt  lines "M h a_1 .. a_k"   (one per set)
and prints G_k(Mmax) = max h over those sets, a valid "local g-table" for windows of length <= Mmax.

usage: python3 -I g9small_brute_claude.py Mmax n outdir [hexact [kmin]]
"""
import sys, os, subprocess
from itertools import combinations
from collections import Counter

Mmax, n, out = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
HEX = sys.argv[4] if len(sys.argv) > 4 else '/tmp/hexact'
KMIN = int(sys.argv[5]) if len(sys.argv) > 5 else 1
os.makedirs(out, exist_ok=True)

def fac(x):
    f = Counter(); p = 2
    while p * p <= x:
        while x % p == 0: f[p] += 1; x //= p
        p += 1
    if x > 1: f[x] += 1
    return f
F = {x: fac(x) for x in range(2, Mmax + 1)}

def key(S):
    e = Counter()
    for a in S: e.update(F[a])
    return (max(S), tuple(sorted(e.items())))

G = {}
for k in range(KMIN, n + 1):
    sets = []
    for M in range(2, Mmax + 1):
        for rest in combinations(range(2, M), k - 1):
            sets.append(rest + (M,))
    keys = {}
    for S in sets:
        keys.setdefault(key(S), S)
    reps = list(keys.items())
    inp = ''.join(' '.join(map(str, S)) + '\n' for _, S in reps)
    res = subprocess.run([HEX, 'max'], input=inp, capture_output=True, text=True, check=True).stdout.split('\n')
    hk = {}
    for (kk, S), line in zip(reps, res):
        t = line.split()
        i = t.index('MAX')
        assert list(map(int, t[:i])) == sorted(S), (line, S)
        hk[kk] = int(t[i + 1])
    with open(os.path.join(out, f'maxh_k{k}.txt'), 'w') as f:
        for S in sets:
            f.write(f"{max(S)} {hk[key(S)]} " + ' '.join(map(str, S)) + '\n')
    G[k] = max(hk.values())
    print(f"k={k} sets={len(sets)} demand_vectors={len(reps)} G_k({Mmax})={G[k]}", flush=True)
print("GTABLE", ','.join(str(G.get(k, '?')) for k in range(1, n)), "G_n", G[n])
