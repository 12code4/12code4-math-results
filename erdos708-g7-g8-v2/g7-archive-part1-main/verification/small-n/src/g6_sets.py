"""g(6) <= 8 reduction: list all 6-sets A subset GS(M;6) with max A = M, for 7 <= M <= MMAX.
GS(M;6) = d in [2,M] not W'-packable at (6,2) relative to L = M (definition as in the v1 paper).
Uses gs_table.packable2 (refA, written from the definition). Output: batch lines '9 LIMIT a1..a6'.
usage: python3 -I g6_sets.py GS_TABLE_DIR MMAX LIMIT > lines.txt  (summary on stderr)"""
import sys
from itertools import combinations
sys.path.insert(0, sys.argv[1])
import gs_table
MMAX, LIM = int(sys.argv[2]), sys.argv[3]
Om = gs_table.omega_table(MMAX + 1)
tot = 0
for M in range(7, MMAX + 1):
    G = [d for d in range(2, M + 1) if not gs_table.packable2(d, M, 6, Om)]
    if M not in G:
        if G: print(f"M={M} |GS|={len(G)} (M not in GS) sets=0", file=sys.stderr)
        continue
    rest = [d for d in G if d < M]
    cnt = 0
    for c in combinations(rest, 5):
        print("9", LIM, *c, M); cnt += 1
    tot += cnt
    print(f"M={M} |GS|={len(G)} sets={cnt}", file=sys.stderr)
print(f"TOTAL sets {tot}; last M with GS nonempty checked up to {MMAX}", file=sys.stderr)
