"""check3/validate_small.py -- build T for small m x k layers from enum's histogram and
compare tr(T^N) (exact Python ints) with brute-force Eulerian-orientation counts of
Z_m x Z_k x Z_N from ./brute (plain DFS, no transfer matrix).  Also checks T symmetric.

T(a,b) = N(d), d_s = 2 - a_s + b_s  (a = vertical bits below the layer, b = above; bit 1 = up).
"""
import subprocess, sys, time
import numpy as np

HERE = __file__.rsplit('/', 1)[0] or '.'


def load_T(m, k):
    V = m * k
    N = np.fromfile(f'{HERE}/data/N_{m}x{k}.bin', dtype=np.uint32).astype(object)
    assert len(N) == 3 ** V
    S = 1 << V
    B3 = [sum(3 ** s for s in range(V) if a >> s & 1) for a in range(S)]
    C = (3 ** V - 1) // 2
    T = np.empty((S, S), dtype=object)
    for a in range(S):
        for b in range(S):
            T[a, b] = int(N[C - B3[a] + B3[b]])
    return T


def trpow(T, n):
    P = T.copy()
    for _ in range(n - 1):
        P = P.dot(T)
    return int(sum(P[i, i] for i in range(P.shape[0])))


def brute(m, k, n):
    return int(subprocess.check_output([f'{HERE}/brute', '3d', str(m), str(k), str(n)]).decode())


cases = [(2, 2, [2, 3, 4, 5]), (3, 2, [2, 3]), (2, 3, [2, 3]), (4, 2, [2]), (3, 3, [2])]
allok = True
for m, k, Ns in cases:
    T = load_T(m, k)
    sym = all(T[a, b] == T[b, a] for a in range(T.shape[0]) for b in range(a))
    print(f'layer {m}x{k}: states={T.shape[0]}  T symmetric: {sym}')
    allok &= sym
    for n in Ns:
        t0 = time.time(); tr = trpow(T, n); t1 = time.time(); br = brute(m, k, n); t2 = time.time()
        ok = tr == br
        allok &= ok
        print(f'  N={n}: tr(T^N)={tr}  brute={br}  {"OK" if ok else "MISMATCH"}  ({t1-t0:.1f}s / {t2-t1:.1f}s)')
print('ALL OK' if allok else 'FAILURE')
