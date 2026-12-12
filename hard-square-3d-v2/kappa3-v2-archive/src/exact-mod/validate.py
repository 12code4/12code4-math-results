"""Validation of ringcert.c on tiny cases, written from the statement only.

1. M built literally from the definition (sites (u,z), u in Z/2a, z in Z/B);
   compare ringcert's W = M M^T V with numpy/int on random integer V.
2. Brute-force independent-set counts of Z^3 / <(a,a,0),(0,0,B),(L,-L,0)>,
   built from (x,y,z) with the quotient taken by rational coordinates in the
   lattice basis (no u,v used), compared with tr((M M^T)^L).
usage: python3 validate.py path/to/ringcert scratchdir
"""
import sys, os, random, subprocess, itertools
from fractions import Fraction
import numpy as np

RING, SCR = sys.argv[1], sys.argv[2]


def indep_masks(B):
    return [m for m in range(1 << B) if all(not ((m >> z) & 1 and (m >> ((z + 1) % B)) & 1) for z in range(B))]


def build_M(a, B):
    S = indep_masks(B)
    L = len(S)
    n = L ** a
    # layer masks: bit (u*B + z) for site (u,z), u in Z/2a
    Emask = np.zeros(n, dtype=np.int64)
    Omask = np.zeros(n, dtype=np.int64)
    for k in range(n):
        r = [(k // L ** i) % L for i in range(a)]          # index = sum r_i L^i
        e = o = 0
        for i in range(a):
            for z in range(B):
                if (S[r[i]] >> z) & 1:
                    e |= 1 << ((2 * i) * B + z)             # E-line i at u = 2i
                    o |= 1 << (((2 * i + 1) % (2 * a)) * B + z)  # O-line i at u = 2i+1
        Emask[k], Omask[k] = e, o
    full = (1 << (2 * a * B)) - 1
    def shift_u(m, d):   # move every site (u,z) to (u+d mod 2a, z)
        sh = (d % (2 * a)) * B
        return ((m << sh) | (m >> (2 * a * B - sh))) & full
    NE = np.array([shift_u(int(e), 1) | shift_u(int(e), -1) for e in Emask], dtype=np.int64)
    Mi = ((NE[:, None] & Omask[None, :]) == 0).astype(np.int64)
    return S, Mi


def torus_count(a, B, Lv):
    basis = [(a, a, 0), (0, 0, B), (Lv, -Lv, 0)]
    # invert basis matrix (rows) with Fractions: w = c . basis  =>  c = w . basis^{-1}
    Mb = [[Fraction(x) for x in row] for row in basis]
    # Gauss-Jordan inverse
    n = 3
    A = [row[:] + [Fraction(int(i == j)) for j in range(n)] for i, row in enumerate(Mb)]
    for col in range(n):
        piv = next(r for r in range(col, n) if A[r][col] != 0)
        A[col], A[piv] = A[piv], A[col]
        pv = A[col][col]
        A[col] = [x / pv for x in A[col]]
        for r in range(n):
            if r != col and A[r][col] != 0:
                f = A[r][col]
                A[r] = [x - f * y for x, y in zip(A[r], A[col])]
    inv = [row[n:] for row in A]
    det = abs(a * (0 * 0 - B * (-Lv)) - a * (0 * 0 - B * Lv))

    def key(w):
        c = [sum(Fraction(w[i]) * inv[i][j] for i in range(3)) for j in range(3)]
        return tuple(x - (x.numerator // x.denominator) for x in c)

    verts = {}
    R = 2 * (a + B + Lv) + 2
    for x in range(R):
        for y in range(R):
            for z in range(R):
                k = key((x, y, z))
                if k not in verts:
                    verts[k] = (x, y, z)
    assert len(verts) == det, (len(verts), det)
    keys = sorted(verts, key=lambda k: verts[k])
    pos = {k: i for i, k in enumerate(keys)}
    nb = [0] * len(keys)
    for k, (x, y, z) in verts.items():
        for d in [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]:
            j = pos[key((x + d[0], y + d[1], z + d[2]))]
            assert j != pos[k]
            nb[pos[k]] |= 1 << j
    # count independent sets: branch on lowest available vertex, memo on mask
    memo = {}
    sys.setrecursionlimit(10000)

    def cnt(mask):
        if mask == 0:
            return 1
        if mask in memo:
            return memo[mask]
        v = (mask & -mask).bit_length() - 1
        r = cnt(mask & ~(1 << v)) + cnt(mask & ~(1 << v) & ~nb[v])
        memo[mask] = r
        return r
    # order vertices by BFS-ish (sort by coordinates) to keep memo small: relabel by z, then v
    return cnt((1 << len(keys)) - 1), det


def run_apply(a, B, V):
    fin = os.path.join(SCR, f"t_{a}_{B}.u64")
    fout = os.path.join(SCR, f"t_{a}_{B}.w")
    np.asarray(V, dtype='<u8').tofile(fin)
    subprocess.run([RING, "apply", str(a), str(B), fin, fout], check=True, capture_output=True)
    raw = np.fromfile(fout, dtype='<u8').reshape(-1, 2)
    return [int(lo) + (int(hi) << 64) for lo, hi in raw]


ok = True
for (a, B) in [(2, 4), (3, 4), (2, 6), (4, 4), (3, 6), (2, 8)]:
    S, Mi = build_M(a, B)
    n = Mi.shape[0]
    Mf = Mi.astype(np.float64)
    T = np.rint(Mf @ Mf.T).astype(np.int64)   # entries <= L^a < 2^53: float matmul exact
    rng = random.Random(a * 100 + B)
    V = [rng.randrange(1, 1 << 40) for _ in range(n)]
    Vlo = np.array([x & ((1 << 20) - 1) for x in V], dtype=np.int64)
    Vhi = np.array([x >> 20 for x in V], dtype=np.int64)
    Tf = T.astype(np.float64)                  # partial sums < 2^20 * n * L^a < 2^53: exact
    W_ref = [int(l) + (int(h) << 20) for l, h in zip(np.rint(Tf @ Vlo.astype(np.float64)).astype(np.int64),
                                                     np.rint(Tf @ Vhi.astype(np.float64)).astype(np.int64))]
    W = run_apply(a, B, V)
    good = W == W_ref
    ok &= good
    print(f"(a,B)=({a},{B}) L={len(S)} n={n}: ringcert W == explicit (M M^T)V : {good}")
    if n <= 400:
        Tobj = T.astype(object)
        P = np.identity(n, dtype=object)
        for Lv in [1, 2, 3]:
            if 2 * a * B * Lv > 50:
                break
            P = P.dot(Tobj)
            tr = sum(P[i, i] for i in range(n))
            c, det = torus_count(a, B, Lv)
            good = (tr == c)
            ok &= good
            print(f"   L={Lv}: |V|={det} brute-force #indep = {c}, tr((MM^T)^L) = {tr}: {good}")
print("ALL OK" if ok else "FAILURE")
