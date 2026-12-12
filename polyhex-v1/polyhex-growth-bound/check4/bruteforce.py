"""Brute-force check of Lemma 'every DFS tree is a derivation' for a given
order / window, against the check4 grammar closure.

For every fixed polyhex P with n <= nmax cells and every root r in P, run the
real DFS (global tested set T, order relative to incoming direction) and the
grammar in lock-step, and check at every node:
  (a) entry state (absolute) is contained in T when the node is visited;
  (b) the real free list U is a subset of F(t) (both in the same fixed order,
      so U is a sublist of F(t));
  (c) every Sigma_j (absolute) is contained in T when formed;
  (d) every child type is in the closure, every returned (type, exit) is a
      variable of the closure, the root returns (root type, empty).
Also counts pairs per n and compares with the grammar series.
usage: python3 bruteforce.py nmax [config-name]
"""
import sys
import time
from grammar import Grammar, D, rot, add, ball, PAPER_ORDER


def polyhexes(nmax):
    """Fixed polyhexes as frozensets, normalised (min cell at origin)."""
    def norm(cells):
        m = min(cells)
        return frozenset((a - m[0], b - m[1]) for a, b in cells)
    layer = {norm([(0, 0)])}
    out = [layer]
    for n in range(2, nmax + 1):
        new = set()
        for P in layer:
            for c in P:
                for d in D:
                    u = add(c, d)
                    if u not in P:
                        new.add(norm(P | {u}))
        layer = new
        out.append(layer)
    return out


def check_config(g, nmax, verbose=True):
    g.closure()
    nW = g.n
    absW = [[rot(c, r) for c in g.W] for r in range(6)]
    fails = 0
    pairs = [0] * (nmax + 1)

    def cells_abs(mask, v, r):
        res = []
        i = 0
        while mask:
            if mask & 1:
                c = absW[r][i]
                res.append((v[0] + c[0], v[1] + c[1]))
            mask >>= 1
            i += 1
        return res

    def run(P, root):
        T = {root}

        def visit(v, r, t, isroot):
            nonlocal T
            S = t[1]
            if not all(c in T for c in cells_abs(S, v, r)):
                raise AssertionError('entry state not in T')
            ordr = g.root_order if isroot else g.order
            U = [k for k in ordr if add(v, D[(k + r) % 6]) not in T]
            F = g.free_list(t)
            if not set(U) <= set(F):
                raise AssertionError('U not in F(t)')
            for k in range(6):
                T.add(add(v, D[k]))
            children = [k for k in U if add(v, D[(k + r) % 6]) in P]
            sig = S
            for k in F:
                sig |= g.dbit[k]
            if not all(c in T for c in cells_abs(sig, v, r)):
                raise AssertionError('Sigma_0 not in T')
            for k in children:
                ct = (False, g.child_state(k, sig))
                if ct not in g.types:
                    raise AssertionError('child type not in closure')
                ka = (k + r) % 6
                o = visit(add(v, D[ka]), ka, ct, False)
                if (g.types[ct], o) not in g.var:
                    raise AssertionError('(type, exit) not a variable')
                sig |= g.lift_exit(k, o)
                if not all(c in T for c in cells_abs(sig, v, r)):
                    raise AssertionError('Sigma_j not in T')
            return g.exit_of(t, sig)
        o = visit(root, 0, g.root_type(), True)
        assert o == 0
        assert T >= P  # every cell visited -> tested
    t0 = time.time()
    layers = polyhexes(nmax)
    for n, layer in enumerate(layers, 1):
        for P in layer:
            for root in P:
                try:
                    run(P, root)
                except AssertionError as e:
                    fails += 1
                    if fails < 5:
                        print('FAIL', n, sorted(P), root, e)
                pairs[n] += 1
        if verbose:
            print('n=%d A(n)=%d pairs=%d fails=%d (%.0fs)'
                  % (n, len(layer), pairs[n], fails, time.time() - t0), flush=True)
    return [len(l) for l in layers], pairs, fails


CONFIGS = {
    'paper': dict(order=PAPER_ORDER, R=2),
    # different order, asymmetric window: B(2) plus the radius-3 cells "ahead"
    'alt1': dict(order=[0, -1, 1, 2, -2, 3],
                 window=ball(2) + [c for c in ball(3) if c not in ball(2) and c[0] >= 1]),
    # another order, asymmetric window B(1) + part of the radius-2 ring, other
    # root order, no exit restriction
    'alt2': dict(order=[1, -1, 0, 3, 2, -2], root_order=[3, 1, 5, 0, 2, 4],
                 window=ball(1) + [(2, 0), (2, -1), (1, 1), (0, 2), (-1, 2), (2, -2)],
                 exit_mode='none'),
}

_W29 = ball(2) + [c for c in ball(3) if c not in ball(2) and (c[0] >= 1 or c[0] + c[1] >= 2)]
CONFIGS['fwd29'] = dict(order=PAPER_ORDER, window=_W29)
CONFIGS['ord1m1_fwd29'] = dict(order=[1, -1, 0, 2, -2, 3], window=_W29)
CONFIGS['ordm11_fwd29'] = dict(order=[-1, 1, 0, 2, -2, 3], window=_W29)

if __name__ == '__main__':
    nmax = int(sys.argv[1])
    name = sys.argv[2] if len(sys.argv) > 2 else 'paper'
    g = Grammar(**CONFIGS[name])
    print(name, 'window', len(g.W), 'cells; closure', g.closure())
    A, pairs, fails = check_config(g, nmax)
    from system import System
    g.build_dag()
    S = System.from_grammar(g)
    ser = S.series(nmax)[S.root_var]
    print('A(n)      =', A)
    print('n*A(n)    =', pairs[1:])
    print('g_root(n) =', ser[1:])
    assert all(ser[n] >= pairs[n] for n in range(1, nmax + 1))
    print('total pairs', sum(pairs), 'failures', fails)

