"""Truncated power series of the total tree GF from a slot DAG (referee's own flat DAG or lead's fast_n DAG).
usage: series_dag.py d N [lead]"""
import sys, os, pickle, gzip, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


def series(nslot, start, stages, final_slot, final_type, roots, T, N):
    Psi = np.zeros((T, N + 1), dtype=np.int64)
    for _ in range(N):
        V = np.zeros((nslot, N + 1), dtype=np.int64)
        V[start, 0] = 1
        for src, dst, ch in stages:
            if len(src) == 0:
                continue
            a = V[src]; b = Psi[ch]
            prod = np.zeros_like(a)
            for i in range(N + 1):
                prod[:, i:] += a[:, i:i + 1] * b[:, :N + 1 - i]
            for i in range(N + 1):
                np.add.at(V[:, i], dst, prod[:, i])
        Ph = np.zeros((T, N + 1), dtype=np.int64)
        for i in range(N + 1):
            np.add.at(Ph[:, i], final_type, V[final_slot, i])
        new = np.zeros_like(Psi); new[:, 1:] = Ph[:, :N]
        Psi = new
    tot = Psi[roots].sum(axis=0)
    assert tot.max() < 2 ** 62
    return [int(c) for c in tot[1:]]


if __name__ == '__main__':
    d, N = int(sys.argv[1]), int(sys.argv[2])
    if len(sys.argv) > 3 and sys.argv[3] == 'lead':
        S = pickle.load(gzip.open(f'/tmp/ref_d{d}N.pkl.gz'))
        stages = [(np.asarray(a), np.asarray(b), np.asarray(c)) for a, b, c in S['stages']]
        print(f'lead DAG d={d} n<={N}:', series(S['nslots'], S['start_slot'], stages, S['final_slot'], S['final_type'],
                                         np.array(S['root_ids']), len(S['types']), N))
    else:
        F = pickle.load(gzip.open(f'/tmp/ref_flat{d}.pkl.gz'))
        stages = [(np.array(a, dtype=np.int64), np.array(b, dtype=np.int64), np.array(c, dtype=np.int64)) for a, b, c in F['stages']]
        fs = np.array([s for s, _ in F['finals']]); ft = np.array([t for _, t in F['finals']])
        roots = np.array([F['idx'][t] for t in F['roots']])
        print(f'referee DAG d={d} n<={N}:', series(F['nslot'], np.array(F['start']), stages, fs, ft, roots, len(F['order']), N))
