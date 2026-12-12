"""Validation of tube_exact.c on tiny cases (third independent check, 2026-12-04).

(1) Dense M from the theorem text; compare exact integer M^T v and M M^T v from the C program
    (mode `apply`) for random integer v, all a <= 3, B in {2, 4}.
(2) Geometry: |I(Z^3 / <(a,a,0),(0,0,B),(L,-L,0)>)| built from (x,y,z) with the six axis
    neighbours (lattice-membership test by exact rational solve), counted by brute-force
    backtracking, equals tr((M M^T)^L) from the dense M.
(3) Dense eigenvalue lambda_max(M M^T)^(1/2N) for the tiny cases (for the record).
Usage: python3 validate_small.py <path to tube_exact binary> <workdir>
"""
import sys, os, random, subprocess, itertools
from fractions import Fraction
import numpy as np

BIN, WD = sys.argv[1], sys.argv[2]
os.makedirs(WD, exist_ok=True)


def masks(B):
    full = (1 << B) - 1
    out = []
    for m in range(1 << B):
        rot = ((m << 1) | (m >> (B - 1))) & full
        if m & rot == 0:
            out.append(m)
    return out


def states(a, B):
    ms = masks(B)
    n = len(ms)
    st = []
    for idx in range(n ** a):
        r, x = [], idx
        for _ in range(a):
            r.append(x % n); x //= n
        st.append(tuple(ms[q] for q in r))
    return st


def dense_M(a, B):
    st = states(a, B)
    N = len(st)
    M = np.zeros((N, N), dtype=object)
    for i, s in enumerate(st):
        for j, t in enumerate(st):
            ok = all(s[k] & (t[k] | t[(k - 1) % a]) == 0 for k in range(a))
            M[i, j] = 1 if ok else 0
    return M


def apply_C(a, B, v):
    fi, fo = os.path.join(WD, 'in.txt'), os.path.join(WD, 'out.txt')
    with open(fi, 'w') as f:
        f.write('\n'.join(str(x) for x in v) + '\n')
    subprocess.run([BIN, 'apply', str(a), str(B), fi, fo], check=True, capture_output=True)
    y, w = [], []
    for line in open(fo):
        p, q = line.split(); y.append(int(p)); w.append(int(q))
    return y, w


# ---------- geometry ----------
def det3(m):
    return (m[0][0] * (m[1][1] * m[2][2] - m[1][2] * m[2][1]) - m[0][1] * (m[1][0] * m[2][2] - m[1][2] * m[2][0])
            + m[0][2] * (m[1][0] * m[2][1] - m[1][1] * m[2][0]))


def in_lattice(p, G):
    # solve c * G = p (G rows are generators) by Cramer; p in lattice iff c integral
    D = det3(G)
    for i in range(3):
        Gi = [list(r) for r in G]
        Gi[i] = list(p)
        if det3(Gi) % D != 0:
            return False
    return True


def quotient_count(a, B, L):
    G = [(a, a, 0), (0, 0, B), (L, -L, 0)]
    reps = [(0, 0, 0)]
    def find(p):
        for i, r in enumerate(reps):
            if in_lattice((p[0] - r[0], p[1] - r[1], p[2] - r[2]), G):
                return i
        return -1
    adj = {}
    k = 0
    while k < len(reps):
        p = reps[k]
        nb = set()
        for d in [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]:
            q = (p[0] + d[0], p[1] + d[1], p[2] + d[2])
            j = find(q)
            if j < 0:
                reps.append(q); j = len(reps) - 1
            nb.add(j)
        assert k not in nb, "loop"
        adj[k] = nb
        k += 1
    nv = len(reps)
    assert nv == abs(det3(G)), (nv, det3(G))
    # count independent sets: backtracking over vertices in BFS order
    nbm = [0] * nv
    for i in range(nv):
        for j in adj[i]:
            nbm[i] |= 1 << j
    from functools import lru_cache
    sys.setrecursionlimit(10000)
    def count(i, forbidden):
        if i == nv:
            return 1
        c = count(i + 1, forbidden)
        if not (forbidden >> i) & 1:
            c += count(i + 1, forbidden | nbm[i])
        return c
    return nv, count(0, 0)


def main():
    random.seed(20261204)
    rep = []
    for (a, B) in [(1, 2), (1, 4), (2, 2), (2, 4), (3, 2), (3, 4), (1, 6), (2, 6)]:
            M = dense_M(a, B)
            N = M.shape[0]
            for trial in range(3):
                v = [random.randrange(0, 1 << 60) for _ in range(N)]
                vv = np.array(v, dtype=object)
                y_d = M.T.dot(vv); w_d = M.dot(y_d)
                y_c, w_c = apply_C(a, B, v)
                assert list(y_d) == y_c and list(w_d) == w_c, (a, B, trial)
            Mf = M.astype(float)
            lam = max(np.linalg.eigvalsh(Mf @ Mf.T))
            rep.append(f"(1) a={a} B={B} states={N}: C apply == dense M^T v and M M^T v (3 random 60-bit vectors); "
                       f"lambda^(1/2N) = {lam ** (1 / (2 * a * B)):.10f}")
            print(rep[-1], flush=True)
    for (a, B, L) in [(1, 2, 1), (1, 2, 3), (1, 4, 2), (2, 2, 1), (2, 2, 2), (2, 4, 1), (3, 2, 1), (3, 2, 2), (2, 4, 2), (1, 6, 2), (3, 4, 1)]:
        M = dense_M(a, B)
        A = M.dot(M.T)
        P = np.identity(A.shape[0], dtype=object)
        for _ in range(L):
            P = P.dot(A)
        tr = sum(P[i, i] for i in range(A.shape[0]))
        nv, cnt = quotient_count(a, B, L)
        assert cnt == tr, (a, B, L, cnt, tr)
        rep.append(f"(2) a={a} B={B} L={L}: |V|={nv}, |I(Z^3/Gamma)| = {cnt} = tr((MM^T)^L)")
        print(rep[-1], flush=True)
    print("ALL OK")


main()
