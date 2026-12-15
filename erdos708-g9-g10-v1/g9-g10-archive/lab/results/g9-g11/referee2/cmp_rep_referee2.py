"""Referee 2: compare own residue (enum_referee2 output on stdin: 'M e_2 e_3 ..') with a rep file.
Checks: (a) e -> min M from my enumeration equals the rep file's (e, M) map exactly;
(b) each rep line is a genuine n-set (distinct, sorted, r-smooth, max = M) with that demand.
usage: python3 cmp_rep_referee2.py r n repfile < enum_output"""
import sys
r, n, repf = int(sys.argv[1]), int(sys.argv[2]), sys.argv[3]
ps = [p for p in range(2, r + 1) if all(p % q for q in range(2, p))]
mine = {}; lines = 0
for line in sys.stdin:
    t = tuple(map(int, line.split())); lines += 1
    M, e = t[0], t[1:]
    if e not in mine or M < mine[e]: mine[e] = M
rep = {}; bad = 0
for line in open(repf):
    A = list(map(int, line.split()))
    if len(A) != n or len(set(A)) != n or A != sorted(A): bad += 1; print("bad set", A); continue
    e = [0] * len(ps)
    for a in A:
        x = a
        for j, p in enumerate(ps):
            while x % p == 0: x //= p; e[j] += 1
        if x != 1: bad += 1; print("not r-smooth", A)
    e = tuple(e)
    if e in rep: bad += 1; print("dup e", A)
    rep[e] = A[-1]
miss = [e for e in mine if e not in rep]
extra = [e for e in rep if e not in mine]
diffM = [e for e in mine if e in rep and mine[e] != rep[e]]
print("r=%d n=%d: my residue lines %d, my distinct e %d, rep lines %d; missing-from-rep %d, extra-in-rep %d, M differs %d, bad %d"
      % (r, n, lines, len(mine), len(rep), len(miss), len(extra), len(diffM), bad))
for e in (miss[:5] + extra[:5] + diffM[:5]): print("  e", e, mine.get(e), rep.get(e))
