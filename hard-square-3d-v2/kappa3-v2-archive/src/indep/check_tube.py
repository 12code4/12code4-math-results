#!/usr/bin/env python3
"""Independent check (referee) of the diagonal-tube theorem, Step 3 and the final claim.

For tiny a, B we compare, for several L, two exact numbers:
  (A) tr((M M^T)^L) with M built *literally* from the theorem's definition
      (E-line i at u = 2i, O-line i at u = 2i+1, u mod 2a, lines are z-cycles C_B);
  (B) the number of independent sets of the finite graph
      G_L = Z^3 / <(a,a,0), (0,0,B), (L,-L,0)>,
      built only from (x,y,z) coordinates (Hermite normal form for canonical
      representatives, six axis neighbours), counted by a generic frontier DP.
Equality for all L means the v-layer decomposition (Step 3) is exactly right and
|G_L| = 2aBL = 2NL, so lambda(MM^T)^{1/(2N)} is the tube's free energy.

Usage: python3 check_tube.py
"""
import itertools, math, sys
import numpy as np


def line_masks(B):
    """Independent sets of the z-cycle C_B as bitmasks (bit z = site z), increasing order."""
    out = []
    for m in range(1 << B):
        rot = ((m << 1) | (m >> (B - 1))) & ((1 << B) - 1)
        if m & rot == 0:
            out.append(m)
    return out


def build_M_literal(a, B):
    lm = line_masks(B)
    states = list(itertools.product(lm, repeat=a))  # tuple index i = line i
    nS = len(states)
    M = np.zeros((nS, nS), dtype=np.int64)
    for si, s in enumerate(states):
        for ti, t in enumerate(states):
            ok = True
            for i in range(a):           # E-line at u = 2i
                u = 2 * i
                for du in (-1, 1):
                    uo = (u + du) % (2 * a)  # odd u
                    j = (uo - 1) // 2        # O-line index with u = 2j+1
                    if s[i] & t[j]:
                        ok = False
                        break
                if not ok:
                    break
            M[si, ti] = 1 if ok else 0
    return M


# ---------- Z^3 quotient graph from (x,y,z) only ----------
def hnf_upper(rows):
    """Row-style Hermite normal form (upper triangular, positive diagonal) of a full-rank 3x3 integer matrix."""
    A = [list(r) for r in rows]
    n = 3
    for col in range(n):
        # Euclid on rows col..n-1 in this column
        while True:
            nz = [r for r in range(col, n) if A[r][col] != 0]
            if len(nz) <= 1:
                break
            piv = min(nz, key=lambda r: abs(A[r][col]))
            for r in nz:
                if r != piv:
                    q = A[r][col] // A[piv][col]
                    A[r] = [x - q * y for x, y in zip(A[r], A[piv])]
        nz = [r for r in range(col, n) if A[r][col] != 0]
        assert nz, "singular lattice"
        A[col], A[nz[0]] = A[nz[0]], A[col]
        if A[col][col] < 0:
            A[col] = [-x for x in A[col]]
    return A


def quotient_graph(gens):
    H = hnf_upper(gens)
    h = [H[0][0], H[1][1], H[2][2]]

    def canon(p):
        p = list(p)
        for k in range(3):
            q = p[k] // h[k]
            p = [x - q * y for x, y in zip(p, H[k])]
        return tuple(p)

    verts = [(x, y, z) for x in range(h[0]) for y in range(h[1]) for z in range(h[2])]
    idx = {v: i for i, v in enumerate(verts)}
    assert all(canon(v) == v for v in verts)
    adj = [set() for _ in verts]
    for v in verts:
        for d in ((1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)):
            w = canon((v[0] + d[0], v[1] + d[1], v[2] + d[2]))
            j = idx[w]
            i = idx[v]
            if j == i:
                raise ValueError("loop edge: lattice contains a unit vector")
            adj[i].add(j)
    return len(verts), adj


def greedy_order(n, adj):
    done = [False] * n
    order = []
    active = set()
    remaining_deg = [len(adj[i]) for i in range(n)]
    for _ in range(n):
        best, bestkey = None, None
        cand = set()
        for x in active:
            cand.update(j for j in adj[x] if not done[j])
        if not cand:
            cand = {next(i for i in range(n) if not done[i])}
        for c in cand:
            # frontier size after adding c
            newly_closed = sum(1 for x in adj[c] if x in active and all(done[y] or y == c for y in adj[x]))
            opens = 1 if any(not done[y] and y != c for y in adj[c]) else 0
            key = (len(active) - newly_closed + opens, c)
            if bestkey is None or key < bestkey:
                best, bestkey = c, key
        c = best
        done[c] = True
        order.append(c)
        active.add(c)
        active = {x for x in active if any(not done[y] for y in adj[x])}
    return order


def count_independent_sets(n, adj):
    order = greedy_order(n, adj)
    pos = {v: k for k, v in enumerate(order)}
    dp = {0: 1}
    processed = [False] * n
    maxw = 0
    for v in order:
        nb_mask = 0
        for w in adj[v]:
            if processed[w]:
                nb_mask |= 1 << w
        new = {}
        for st, c in dp.items():
            new[st] = new.get(st, 0) + c
            if st & nb_mask == 0:
                st2 = st | (1 << v)
                new[st2] = new.get(st2, 0) + c
        processed[v] = True
        # retire vertices with no unprocessed neighbours
        retire = 0
        for w in list(adj[v]) + [v]:
            if processed[w] and all(processed[y] for y in adj[w]):
                retire |= 1 << w
        if retire:
            keep = ~retire
            dp2 = {}
            for st, c in new.items():
                k = st & keep
                dp2[k] = dp2.get(k, 0) + c
            dp = dp2
        else:
            dp = new
        maxw = max(maxw, len(dp))
    assert list(dp.keys()) == [0]
    return dp[0], maxw


def trace_power_exact(A, L):
    A = A.astype(object)
    P = np.identity(A.shape[0], dtype=object)
    for _ in range(L):
        P = P.dot(A)
    return int(sum(P[i, i] for i in range(A.shape[0])))


def main():
    cases = [(1, 2, [1, 2, 3, 4, 5]), (1, 4, [1, 2, 3, 4]), (1, 6, [1, 2, 3]),
             (2, 2, [1, 2, 3, 4]), (2, 4, [1, 2, 3]), (3, 2, [1, 2, 3]),
             (3, 4, [1, 2]), (2, 6, [1, 2])]
    allok = True
    for a, B, Ls in cases:
        M = build_M_literal(a, B)
        A = M @ M.T
        lam = max(np.linalg.eigvalsh(A.astype(float)))
        N = a * B
        for L in Ls:
            gens = [(a, a, 0), (0, 0, B), (L, -L, 0)]
            n, adj = quotient_graph(gens)
            assert n == 2 * N * L, (n, 2 * N * L)
            cnt, w = count_independent_sets(n, adj)
            tr = trace_power_exact(A, L)
            ok = (cnt == tr)
            allok &= ok
            print(f"a={a} B={B} L={L} |V|={n} I(G_L)={cnt} tr((MM^T)^L)={tr} "
                  f"{'OK' if ok else 'MISMATCH'} (dp width {w})", flush=True)
        print(f"  a={a} B={B}: lambda(MM^T)^(1/2N) = {lam ** (1 / (2 * N)):.10f}", flush=True)
    print("ALL OK" if allok else "SOME MISMATCH")


if __name__ == "__main__":
    main()
