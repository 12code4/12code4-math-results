"""Erdos #708: compare g9small_search_claude.c against brute force (2026-12-13, Claude).

Inputs: maxh file from g9small_brute_claude.py (lines "M h a_1 .. a_n", all n-sets with max M),
threshold T, leaves of the search run WITH saturation and leaves of the run with -nosat
(lines "L M a_1 .. a_n"), and the M range of the search runs.
Checks (Bad = sets with exact max-window h >= T+1, M in range):
  (1) every Bad set is a -nosat leaf            (soundness of ELEM, GRP, C1/C2 node rules, CERT)
  (2) every Bad set that satisfies SAT1 and SAT2 (re-implemented here) is a leaf of the default run
  (3) for every Bad set A, the maximal-sum B in F(A) = {n-sets B, max B = M, prod A | prod B}
      (brute force over all n-sets with max M) is again Bad and satisfies SAT1, SAT2 (Lemma SAT test;
      on a random sample of 400 Bad sets when there are more)
usage: python3 -I g9small_validate_claude.py maxh.txt T leaves_sat.txt leaves_nosat.txt Mlo Mhi
"""
import sys
from math import prod
from itertools import combinations
mf, T, ls, ln, Mlo, Mhi = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], int(sys.argv[5]), int(sys.argv[6])

def rd(f):
    return {tuple(map(int, l.split()[2:])) for l in open(f) if l.startswith('L ')}
LS, LN = rd(ls), rd(ln)
H = {}
for l in open(mf):
    t = list(map(int, l.split()))
    if Mlo <= t[0] <= Mhi: H[tuple(t[2:])] = t[1]
bad = [S for S, h in H.items() if h >= T + 1]

def sat1(S):
    M = max(S); s = set(S)
    return all(y in s for x in S for y in range(2 * x, M + 1, x))
def sat2(S):
    M = max(S); s = set(S)
    for a, b in combinations(S, 2):
        if M in (a, b): continue
        ab = a * b
        for c in range(2, M + 1):
            if c in s: continue
            for d in range(c + 1, M + 1):
                if d in s: continue
                if c + d > a + b and (c * d) % ab == 0: return False
    return True

ok = True
miss1 = [S for S in bad if S not in LN]
satbad = [S for S in bad if sat1(S) and sat2(S)]
miss2 = [S for S in satbad if S not in LS]
print(f"M {Mlo}..{Mhi} T={T}: sets={len(H)} bad={len(bad)} bad_saturated={len(satbad)} "
      f"leaves_sat={len(LS)} leaves_nosat={len(LN)} missing_nosat={len(miss1)} missing_sat={len(miss2)}")
for S in miss1[:10] + miss2[:10]: print("MISSING", S, H[S])
# (3) Lemma SAT on the data
byM = {}
for S in H: byM.setdefault(max(S), []).append(S)
nfail3 = 0
import random
random.seed(1)
sample = bad if len(bad) <= 400 else random.sample(bad, 400)    # (3) on at most 400 bad sets
for M in byM: byM[M].sort(key=sum, reverse=True)
for A in sample:
    PA = prod(A)
    best = next(B for B in byM[max(A)] if prod(B) % PA == 0)
    if not (H[best] >= T + 1 and sat1(best) and sat2(best)): nfail3 += 1; print("SATFAIL", A, best)
print(f"lemma SAT: {len(sample)} bad sets tested, maximal-sum representative bad and saturated for all but {nfail3}")
print("RESULT", "PASS" if not miss1 and not miss2 and not nfail3 else "FAIL")
