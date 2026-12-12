"""Adaptive-memory PT automaton on Z^d (prototype; JOURNAL Entry 29).

Same as build_zd in pt_automaton.py, except that the trimming threshold depends on the
candidate state: a candidate suffix is trimmed while len + dist(oldest) > K(candidate), with
K(candidate) = k + 2 when a predicate holds and k otherwise.  States are still suffixes of
the walk (visited vertices only), so Lemma U applies unchanged: every SAW is accepted and
the Collatz-Wielandt value is a valid upper bound on mu for ANY predicate.  The predicate
only affects the quality of the bound and the number of states (cf. Couronne 2022, 4.3-4.4).

Predicates (names for --pred):
  none      plain PT at k
  all       plain PT at k+2
  line      oldest m steps of the candidate are one repeated step (m = --m, default k//2 - 1)
  nobridge  candidate has no U-turn a, b, -a (no small-bridge simplification available)
  linenb    line or nobridge
  hot       candidate's k-trim is among the top --frac Perron-weight states of plain PT at k

Usage: python3 src/pt_adaptive.py --d 3 --k 10 --pred line
"""
import argparse
import sys
import time

import numpy as np

sys.path.insert(0, 'src')
from pt_automaton import build_zd, certify  # noqa: E402


def canon(steps):
    relabel, sign, out = {}, {}, []
    for ax, sg in steps:
        if ax not in relabel:
            relabel[ax] = len(relabel)
            sign[ax] = sg
        out.append((relabel[ax], sg * sign[ax]))
    return tuple(out)


def oldest_dist(steps):
    pos = {}
    for ax, sg in steps:
        pos[ax] = pos.get(ax, 0) + sg
    return sum(abs(v) for v in pos.values())


def trim(steps, thr):
    new = list(steps)
    while new and len(new) + oldest_dist(new) > thr:
        new.pop(0)
    return new


def has_uturn(steps):
    for j in range(len(steps) - 2):
        a, c = steps[j], steps[j + 2]
        if a[0] == c[0] and a[1] == -c[1]:
            return True
    return False


def make_pred(name, k, m, hot=None):
    if name == 'block':
        return 'block'
    if name == 'none':
        return lambda s: False
    if name == 'all':
        return lambda s: True

    def line(s):
        return len(s) >= m and len(set(s[:m])) == 1

    def nob(s):
        return not has_uturn(s)

    if name == 'line':
        return line
    if name == 'nobridge':
        return nob
    if name == 'linenb':
        return lambda s: line(s) or nob(s)
    if name == 'hot':
        return lambda s: canon(trim(s, k)) in hot
    raise ValueError(name)


def trim_blocked(steps, d, k):
    """Keep the shortest suffix containing every vertex v with ell(v) + dB(v) <= k, where dB is
    the lattice distance from the endpoint to v avoiding the other candidate vertices."""
    pos = [0] * d
    verts = [tuple(pos)]
    for ax, sg in steps:
        pos[ax] += sg
        verts.append(tuple(pos))
    A = verts[-1]
    n = len(steps)
    occ = set(verts)
    # BFS from A avoiding occupied vertices; a target v is reached when a free neighbour of v is reached
    dist = {A: 0}
    frontier = [A]
    best = {}
    depth = 0
    while frontier and depth < k:
        nxt = []
        for u in frontier:
            for ax in range(d):
                for sg in (1, -1):
                    w = list(u); w[ax] += sg; w = tuple(w)
                    if w in occ:
                        if w not in best:
                            best[w] = dist[u] + 1
                        continue
                    if w not in dist:
                        dist[w] = dist[u] + 1
                        nxt.append(w)
        frontier = nxt
        depth += 1
    # vertex verts[j] was visited n - j steps ago (ell); endpoint is verts[n]
    keep_from = n
    for j in range(n):
        v = verts[j]
        if v in best and (n - j) + best[v] <= k:
            keep_from = j
            break
    return list(steps[keep_from:])


def build_adaptive(d, k, pred, max_states=3_000_000, kextra=0):
    def positions(steps):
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
        moves = [((ax, sg), 1) for ax in range(used) for sg in (1, -1)]
        if used < d:
            moves.append(((used, 1), 2 * (d - used)))
        for (ax, sg), mult in moves:
            e = [0] * d
            e[ax] = sg
            if tuple(e) in occ:
                continue
            new = list(s) + [(ax, sg)]
            if pred == 'block':
                new = trim_blocked(new, d, k + kextra)
            else:
                while new and len(new) + oldest_dist(new) > (k + 2 if pred(canon(new)) else k):
                    new.pop(0)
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


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--d', type=int, default=3)
    ap.add_argument('--k', type=int, default=8)
    ap.add_argument('--pred', default='line')
    ap.add_argument('--m', type=int, default=None)
    ap.add_argument('--frac', type=float, default=0.1)
    ap.add_argument('--kextra', type=int, default=0)
    args = ap.parse_args()
    k, d = args.k, args.d
    m = args.m if args.m is not None else k // 2 - 1
    hot = None
    if args.pred == 'hot':
        st, s0, d0 = build_zd(d, k)
        n = len(st)
        x = np.ones(n)
        from pt_automaton import matvec
        for _ in range(3000):
            y = matvec(s0, d0, x, n) + x
            x = y / y.max()
        cut = np.quantile(x, 1 - args.frac)
        hot = {st[i] for i in range(n) if x[i] >= cut}
    pred = make_pred(args.pred, k, m, hot)
    t0 = time.time()
    states, src, dst = build_adaptive(d, k, pred, kextra=args.kextra)
    est, best, it = certify(src, dst, len(states))
    print(f'd={d} k={k} pred={args.pred} m={m} frac={args.frac if args.pred=="hot" else "-"}: '
          f'{len(states)} states, certified mu <= {float(best):.10f}  ({time.time()-t0:.1f}s)')


if __name__ == '__main__':
    main()
