"""Poenitz-Tittmann finite-memory automaton for SAW upper bounds, with a certificate.

Upper bound on the connective constant mu of a lattice L:
  count walks that never revisit a *remembered* vertex, where the memory is the
  shortest suffix of the walk that still contains every past vertex v with
      ell(v) + dist(current, v) <= k,
  ell(v) = number of steps since v was visited, dist = graph distance in L (no
  obstacles; Poenitz-Tittmann's "Manhattan" relaxation).  Remembered vertices are
  a subset of the visited ones, so every SAW is accepted, hence c_n <= #accepted
  n-walks and mu <= rho(M), M = transfer matrix of the automaton.  Every loop of
  length <= k is forbidden; loops > k may or may not be.

Certificate: for any nonnegative M and any vector x > 0 with M x <= lam * x
(componentwise), rho(M) <= lam (Collatz-Wielandt).  We take x = integer rounding of
the power-iteration eigenvector (+1 so x > 0), compute M x exactly in integers,
and report lam = max_s (Mx)_s / x_s as an exact fraction, rounded up.

States are lumped by the point group of the lattice (exact lumping).

Usage: python pt_automaton.py --lattice sq --k 10 [--check N]
Lattices: sq (Z^2), cub (Z^3), tri (triangular, as Z^2 + (1,1)), hyp4 (Z^4).
Prototype only: pure Python + numpy, meant for k small enough to run in seconds.
"""

import argparse
import itertools
import math
import sys
import time
from fractions import Fraction

import numpy as np


def zd(d):
    nb = []
    for i in range(d):
        for s in (1, -1):
            v = [0] * d
            v[i] = s
            nb.append(tuple(v))
    return nb


def manhattan(v):
    return sum(abs(c) for c in v)


def tri_dist(v):
    a, b = v
    if a * b >= 0:
        return max(abs(a), abs(b))
    return abs(a) + abs(b)


LATTICES = {
    'sq': (zd(2), manhattan),
    'cub': (zd(3), manhattan),
    'hyp4': (zd(4), manhattan),
    'tri': ([(1, 0), (-1, 0), (0, 1), (0, -1), (1, 1), (-1, -1)], tri_dist),
}


def point_group(nbrs):
    """All integer matrices with entries in {-1,0,1} permuting the neighbour set."""
    d = len(nbrs[0])
    nset = set(nbrs)
    group = []
    for ent in itertools.product((-1, 0, 1), repeat=d * d):
        m = [ent[i * d:(i + 1) * d] for i in range(d)]
        img = {tuple(sum(m[i][j] * v[j] for j in range(d)) for i in range(d)) for v in nbrs}
        if img == nset:
            group.append(m)
    return group


def make_canon(group, d):
    def apply(m, v):
        return tuple(sum(m[i][j] * v[j] for j in range(d)) for i in range(d))

    def canon(state):
        return min(tuple(apply(m, v) for v in state) for m in group)

    return canon


def build(lattice, k, max_states=2_000_000):
    nbrs, dist = LATTICES[lattice]
    d = len(nbrs[0])
    group = point_group(nbrs)
    canon = make_canon(group, d)
    origin = (0,) * d
    init = (origin,)
    index = {init: 0}
    states = [init]
    src, dst = [], []
    i = 0
    while i < len(states):
        s = states[i]
        occ = set(s)
        for e in nbrs:
            if e in occ:
                continue  # stepping onto a remembered vertex: forbidden
            new = [tuple(a - b for a, b in zip(v, e)) for v in s] + [origin]
            # trim: drop oldest vertices that can no longer close a loop of length <= k
            while len(new) > 1 and (len(new) - 1) + dist(new[0]) > k:
                new.pop(0)
            c = canon(tuple(new))
            j = index.get(c)
            if j is None:
                j = len(states)
                index[c] = j
                states.append(c)
                if len(states) > max_states:
                    raise RuntimeError('too many states')
            src.append(i)
            dst.append(j)
        i += 1
    return states, np.array(src, dtype=np.int64), np.array(dst, dtype=np.int64), len(group)


def build_zd(d, k, max_states=2_000_000):
    """Same automaton on Z^d, states stored as step sequences (axis, sign) of the
    remembered suffix, canonicalised under the hyperoctahedral group by relabelling
    axes in order of first use and making each axis' first use positive."""
    def canon(steps):
        relabel, sign, out = {}, {}, []
        for ax, sg in steps:
            if ax not in relabel:
                relabel[ax] = len(relabel)
                sign[ax] = sg
            out.append((relabel[ax], sg * sign[ax]))
        return tuple(out)

    def positions(steps):
        # vertices of the suffix relative to the current endpoint, oldest first
        pos = [0] * d
        verts = [tuple(pos)]
        for ax, sg in steps:
            pos[ax] += sg
            verts.append(tuple(pos))
        end = verts[-1]
        return [tuple(a - b for a, b in zip(v, end)) for v in verts]

    init = ()
    index = {init: 0}
    states = [init]
    src, dst = [], []
    i = 0
    while i < len(states):
        s = states[i]
        occ = set(positions(s))
        used = len({ax for ax, _ in s})
        # by symmetry only axes already used, plus one fresh axis (with sign +), are distinct;
        # the fresh axis stands for (d - used) axes x 2 signs.
        moves = [((ax, sg), 1) for ax in range(used) for sg in (1, -1)]
        if used < d:
            moves.append(((used, 1), 2 * (d - used)))
        for (ax, sg), mult in moves:
            e = [0] * d
            e[ax] = sg
            if tuple(e) in occ:
                continue
            new = list(s) + [(ax, sg)]
            while new:
                verts = positions(new)
                if (len(new)) + sum(abs(c) for c in verts[0]) > k:
                    new.pop(0)
                else:
                    break
            c = canon(new)
            j = index.get(c)
            if j is None:
                j = len(states)
                index[c] = j
                states.append(c)
                if len(states) > max_states:
                    raise RuntimeError('too many states')
            for _ in range(mult):
                src.append(i)
                dst.append(j)
        i += 1
    return states, np.array(src, dtype=np.int64), np.array(dst, dtype=np.int64)


def matvec(src, dst, x, n):
    """(M x)_s = sum over transitions s->t of x_t."""
    out = np.zeros(n, dtype=x.dtype)
    np.add.at(out, src, x[dst])
    return out


def count_walks(src, dst, n_states, nmax, z):
    """Number of accepted n-walks from the origin, n = 1..nmax (exact integers)."""
    w = [0] * n_states
    w[0] = 1
    out = []
    pairs = list(zip(src.tolist(), dst.tolist()))
    for _ in range(nmax):
        nw = [0] * n_states
        for s, t in pairs:
            if w[s]:
                nw[t] += w[s]
        w = nw
        out.append(sum(w))
    return out


def certify(src, dst, n, iters=4000, tol=1e-15):
    x = np.ones(n)
    lam_old = 0.0
    for it in range(iters):
        y = matvec(src, dst, x, n) + x  # shift by I: same Perron vector, kills periodicity
        lam = y.max()
        x = y / lam
        if abs(lam - lam_old) < tol * lam and it > 50:
            break
        lam_old = lam
    est = lam - 1.0
    scale = 2 ** 40
    xi = np.floor(x * scale).astype(np.int64) + 1
    mx = matvec(src, dst, xi, n)
    r = mx / xi
    rmax = r.max()
    cand = np.nonzero(r >= rmax * (1 - 1e-12))[0]
    best = max(Fraction(int(mx[c]), int(xi[c])) for c in cand)
    return est, best, it


def ceil_dec(fr, digits=9):
    q = 10 ** digits
    return math.ceil(fr * q) / q


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--lattice', default='sq', choices=sorted(LATTICES) + ['zd'])
    ap.add_argument('--d', type=int, default=3, help='dimension for --lattice zd')
    ap.add_argument('--k', type=int, default=8)
    ap.add_argument('--check', type=int, default=0, help='print accepted-walk counts up to this n')
    a = ap.parse_args()
    t0 = time.time()
    if a.lattice == 'zd':
        states, src, dst = build_zd(a.d, a.k)
        g = 2 ** a.d * math.factorial(a.d)
        a.lattice = f'Z^{a.d}'
        LATTICES[a.lattice] = (zd(a.d), manhattan)
    else:
        states, src, dst, g = build(a.lattice, a.k)
    t1 = time.time()
    est, lam, it = certify(src, dst, len(states))
    t2 = time.time()
    print(f'lattice={a.lattice} k={a.k} |G|={g} states={len(states)} transitions={len(src)} '
          f'power-iter={est:.10f} certified_upper={ceil_dec(lam):.9f} '
          f'(iters={it}, build {t1 - t0:.1f}s, eig {t2 - t1:.1f}s)')
    if a.check:
        nb, _ = LATTICES[a.lattice]
        cnt = count_walks(src, dst, len(states), a.check, len(nb))
        print('accepted walk counts n=1..:', cnt)
    sys.stdout.flush()


if __name__ == '__main__':
    main()
