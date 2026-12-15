"""Referee 2: every (M, e) of my residue (enum_referee2 output on stdin) must be dominated by a checked
set (M' <= M and e' >= e componentwise) from the given list files (sets 'a_1 .. a_n', or the
checker outputs, whose leading set numbers are read up to the first non-number).
usage: python3 dom_referee2.py r file1 [file2 ...] < enum_output"""
import sys
import numpy as np
r = int(sys.argv[1])
ps = [p for p in range(2, r + 1) if all(p % q for q in range(2, p))]
def ev(A):
    e = [0] * len(ps)
    for a in A:
        x = a
        for j, p in enumerate(ps):
            while x % p == 0: x //= p; e[j] += 1
        assert x == 1, A
    return e
rows = []
for f in sys.argv[2:]:
    for line in open(f):
        A = []
        for t in line.split():
            if t.isdigit(): A.append(int(t))
            else: break
        if A: rows.append([max(A)] + ev(A))
K = np.array(rows, dtype=np.int64)
mine = {}
for line in sys.stdin:
    t = tuple(map(int, line.split()))
    if t[1:] not in mine or t[0] < mine[t[1:]]: mine[t[1:]] = t[0]
und = 0
for e, M in mine.items():
    x = np.array((M,) + e)
    if not np.any((K[:, 0] <= M) & np.all(K[:, 1:] >= x[1:], axis=1)): und += 1; print("UNDOMINATED", M, e)
print("checked list %d rows; my distinct e %d; undominated %d" % (len(K), len(mine), und))
