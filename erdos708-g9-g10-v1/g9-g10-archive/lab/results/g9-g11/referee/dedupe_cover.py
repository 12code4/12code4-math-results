"""Check: every TV-residue (M, e) from the referee's enumeration is dominated by a representative
(M_rep <= M, e_rep >= e componentwise).  Valid since h depends only on (window, e), is monotone
in e, and a window of length M contains a window of length M_rep."""
import sys, numpy as np
n, primes = int(sys.argv[1]), [2, 3, 5, 7, 11, 13][:int(sys.argv[2])]
def ev(a):
    out = []
    for p in primes:
        c = 0
        while a % p == 0: a //= p; c += 1
        out.append(c)
    assert a == 1
    return out
reps = []
for line in open(f"../rep_n{n}.txt"):
    A = list(map(int, line.split()))
    if not A: continue
    assert len(A) == n and len(set(A)) == n
    e = np.sum([ev(a) for a in A], axis=0)
    reps.append([max(A)] + list(e))
R = np.array(reps)
res = np.array([list(map(int, l.split())) for l in open(f"tvres_Me_n{n}.txt")])
print("reps", len(R), "residue (M,e)", len(res))
key = {tuple(r) for r in R}
miss = 0; direct = 0
for row in res:
    if tuple(row) in key: direct += 1; continue
    ok = np.any((R[:, 0] <= row[0]) & np.all(R[:, 1:] >= row[1:], axis=1))
    if not ok: miss += 1; print("UNCOVERED", row)
print("direct hits", direct, "uncovered", miss)
