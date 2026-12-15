"""Small numerical checks of Lemma C and Theorem T_d (referee's own code)."""
import sys, time
import numpy as np
from lib import quotient_graph, count_eo, count_eo_brute, min_l1

t0 = time.time()
print("== EO counter self-check ==")
# K5 via Z^2 / <(5,0),(2,1)>
n, E, _ = quotient_graph([[5, 0], [2, 1]])
print("Z2/<(5,0),(2,1)> n=%d edges=%d eps(dp)=%d eps(brute)=%d" % (n, len(E), count_eo(n, E), count_eo_brute(n, E)))
n, E, _ = quotient_graph([[3, 0], [0, 3]])
print("C3xC3 torus: dp=%d brute=%d" % (count_eo(n, E), count_eo_brute(n, E)))
# K9 from Z^4 / Lee code index 9  (x1+2x2+3x3+4x4 = 0 mod 9) HNF rows
B9 = [[9, 0, 0, 0], [7, 1, 0, 0], [6, 0, 1, 0], [5, 0, 0, 1]]
n, E, _ = quotient_graph(B9)
print("Z4 index-9 Lee code: minl1=%d n=%d eps=%d (expect 3230080 = regular tournaments on 9)" % (min_l1(B9, 2), n, count_eo(n, E)))

print("\n== Lemma C: 2-lift chains, eps(G_{j+1}) <= eps(G_j)^2 ==")
def lift_chain(B, steps):
    d = len(B)
    B = [row[:] for row in B]
    out = []
    for j in range(steps + 1):
        # HNF with doubled vector: double row (j mod d) cumulatively -> need triangular form for our reps;
        # we double the diagonal row index i and re-triangularise is not needed if we double row i of a
        # lower-triangular basis: row stays lower-triangular.
        n, E, _ = quotient_graph(B)
        m = min_l1(B, 2)
        e = count_eo(n, E)
        out.append((n, e, m))
        print("  basis %s  n=%d minl1=%d eps=%d  eps^(1/n)=%.6f" % (B, n, m, e, e ** (1.0 / n)))
        i = j % d
        B[i] = [2 * x for x in B[i]]
    for (n1, e1, _), (n2, e2, _) in zip(out, out[1:]):
        assert n2 == 2 * n1
        assert e2 <= e1 * e1, (e1, e2)
        print("  check n=%d->%d: eps2=%d <= eps1^2=%d  ok (ratio %.4f)" % (n1, n2, e2, e1 * e1, e2 / e1 ** 2))

lift_chain([[5, 0], [2, 1]], 3)          # 2D from K5
lift_chain([[7, 0, 0], [2, 1, 0], [3, 0, 1]], 2)   # 3D perfect Lee code index 7
lift_chain([[9, 0, 0, 0], [7, 1, 0, 0], [6, 0, 1, 0], [5, 0, 0, 1]], 1)  # 4D K9 -> index 18

print("\n== 2D: every admissible quotient value >= Lieb (4/3)^(3/2)=%.6f ==" % ((4 / 3) ** 1.5))
from itertools import product
cnt = 0
for a in range(1, 9):
    for c in range(1, 9):
        if a * c > 16 or a * c < 5:
            continue
        for b in range(a):
            B = [[a, 0], [b, c]]
            if min_l1(B, 3) <= 2:
                continue
            n, E, _ = quotient_graph(B)
            e = count_eo(n, E)
            val = e ** (1.0 / n)
            assert val >= (4 / 3) ** 1.5
            cnt += 1
print("  %d admissible 2D quotients of index 5..16 checked, all >= Lieb" % cnt)

print("\n== Theorem T: tr(T_Lambda^N) = eps(G(Lambda x NZ)) ==")
def T_brute(Lam):
    n, E, _ = quotient_graph(Lam)
    m = len(E)
    D = 2 * len(Lam)  # layer degree
    h = D // 2
    bits = np.arange(1 << m, dtype=np.int64)
    ind = np.zeros((n, 1 << m), dtype=np.int8)
    for k, (u, v) in enumerate(E):
        x = ((bits >> k) & 1).astype(np.int8)
        ind[v] += x; ind[u] += 1 - x
    T = np.zeros((1 << n, 1 << n), dtype=object)
    # in-degree h - a_s + b_s ;  delta_s = ind_s - h in {-1,0,1}
    delta = ind.astype(np.int16) - h
    ok = np.all(np.abs(delta) <= 1, axis=0)
    dl = delta[:, ok]
    from collections import Counter
    cnts = Counter(map(tuple, dl.T.tolist()))
    for dvec, c in cnts.items():
        # a_s - b_s = -delta_s; enumerate a,b
        choices = []
        for ds in dvec:
            choices.append([(0, 1)] if ds == 1 else ([(1, 0)] if ds == -1 else [(0, 0), (1, 1)]))
        for combo in product(*choices):
            ai = sum(p[0] << (n - 1 - s) for s, p in enumerate(combo))
            bi = sum(p[1] << (n - 1 - s) for s, p in enumerate(combo))
            T[ai, bi] += c
    return n, T

def check_T(Lam, Ns):
    n, T = T_brute(Lam)
    Tf = T.astype(float)
    assert (T == T.T).all()
    rho = max(abs(np.linalg.eigvals(Tf)))
    print("  Lambda=%s n=%d  T symmetric, rho^(1/n)=%.6f" % (Lam, n, rho ** (1 / n)))
    d = len(Lam) + 1
    for N in Ns:
        B = [row + [0] for row in Lam] + [[0] * (d - 1) + [N]]
        nn, E, _ = quotient_graph(B)
        e = count_eo(nn, E)
        P = np.identity(1 << n, dtype=object)
        for _ in range(N):
            P = P.dot(T)
        tr = sum(P[i, i] for i in range(1 << n))
        print("    N=%d: tr(T^N)=%d  eps(G(Lam x NZ))=%d  %s ; eps^(1/nN)=%.6f" % (N, tr, e, "MATCH" if tr == e else "MISMATCH", e ** (1 / (nn))))
        assert tr == e
    return rho ** (1 / n)

check_T([[5, 0], [2, 1]], [3, 4])                        # d=3, layer K5
check_T([[7, 0, 0], [2, 1, 0], [3, 0, 1]], [3])           # d=4, layer index 7 (perfect Lee code)
print("\ntotal %.1fs" % (time.time() - t0))
print("\n== layer graph of the certificate: eps(C_Lambda) should equal T(0,0)=214460608 ==")
n, E, _ = quotient_graph([[19, 0, 0], [3, 1, 0], [7, 0, 1]])
print("  eps(G(Lambda_19)) =", count_eo(n, E))
print("total %.1fs" % (time.time() - t0))
