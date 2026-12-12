"""Exact root series [x^n] Y_root, n <= N, via numpy int64 on a gbuild DAG
(with an overflow guard: every coefficient is also tracked in float64 and
must stay below 2^62).  usage: python3 series_np.py DAGDIR N"""
import sys
import numpy as np
import cdag


def series(S, N):
    nv, nn = S.nv, S.nn
    Y = np.zeros((nv + 1, N + 1), np.int64)        # row nv = constant 1
    Y[nv, 0] = 1
    for _ in range(N):
        P = np.zeros((nn, N + 1), np.int64)
        Pf = np.zeros((nn, N + 1))
        P[S.start, 0] = 1
        Pf[S.start, 0] = 1
        Yf = Y.astype(float)
        for s, d, v in S.levels:
            w = np.where(v < 0, nv, v)
            A, B, Af, Bf = P[s], Y[w], Pf[s], Yf[w]
            C = np.zeros((len(s), N + 1), np.int64)
            Cf = np.zeros((len(s), N + 1))
            for i in range(N + 1):
                C[:, i:] += A[:, i:i + 1] * B[:, :N + 1 - i]
                Cf[:, i:] += Af[:, i:i + 1] * Bf[:, :N + 1 - i]
            np.add.at(P, d, C)
            np.add.at(Pf, d, Cf)
        assert Pf.max() < 2.0 ** 62
        Yn = np.zeros((nv + 1, N + 1), np.int64)
        Yn[nv, 0] = 1
        np.add.at(Yn[:, 1:], S.end_var, P[S.end_node, :N])
        Y = Yn
    return Y[S.root_var, 1:].tolist()


if __name__ == '__main__':
    S, info = cdag.load(sys.argv[1])
    print(series(S, int(sys.argv[2])))
