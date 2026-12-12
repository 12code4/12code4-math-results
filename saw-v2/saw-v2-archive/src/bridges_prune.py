"""Technique-scout prototype (2026-10-15): rigorous *state pruning* for the top span.

Fact (Entry 3, Theorem 1): in A_L = B_L - sum_{k<L} A_{L-k} B_k the top-span bridge
function B_L enters only with a + sign, so ANY lower bound on B_L(x) is admissible.
The row iteration f_{R+1} = f_R T(x) has nonnegative entries, so zeroing any subset of
coordinates of f at any row (a "beam") can only decrease every later completion:
    B_L^{pruned}(x) <= B_L(x)          [proved: monotonicity of a nonnegative recursion].
So the top span may be evaluated on an adaptively chosen small set of states, never
storing the full transfer matrix.  Question tested here: how many states are needed to
keep the loss  B_L - B_L^{pruned}  far below A_L (which is ~0.3% of B_L at L = 17)?

Pruning rules (per row, after the full row step):
  'f'  : keep the K largest f_R(s)                      (forward beam, implementable)
  'fg' : keep the K largest f_R(s) * g(s), g = completion vector of the full TM
         (oracle importance; tells what a good cheap estimate of g could achieve)

Usage: python bridges_prune.py 10       (float only; L <= 11 in Python)
"""
import math
import sys
import time

import numpy as np

import bridges_tm as bt


def row_step(stages, f, ws):
    c = 0.0
    for st, w in zip(stages, ws):
        n = st['nout']
        g = np.bincount(st['dst'], w * f[st['src']], minlength=n + 1)
        c += g[n]
        f = g[:n]
    f = f.copy()
    f[0] = 0.0
    return f, c


def completion_vector(stages, ws, n0, rows):
    """g(s) = total future completion weight from row-start state s (backward iteration)."""
    g = np.zeros(n0)
    # backward: g = sum over one row of (immediate completion) + T g
    for _ in range(rows):
        h = g.copy()
        h[0] = 0.0
        # go backwards through stages
        vals = h
        insize = [n0] + [st['nout'] for st in stages[:-1]]
        for c in range(len(stages) - 1, -1, -1):
            st, w = stages[c], ws[c]
            ext = np.concatenate([vals[:st['nout']], [1.0]])   # index nout = completion
            vals = np.bincount(st['src'], w * ext[st['dst']], minlength=insize[c])
        gnew = np.zeros(n0)
        gnew[:len(vals)] = vals
        if np.allclose(gnew, g, rtol=1e-14, atol=0):
            g = gnew
            break
        g = gnew
    return g


def pruned_value(stages, x, n0, K, mode, g=None, maxrows=3000):
    ws = [st['mult'] * x ** st['deg'] for st in stages]
    f = np.zeros(n0)
    f[0] = 1.0
    P = 0.0
    active_max = 0
    for R in range(maxrows):
        f, c = row_step(stages, f, ws)
        P += c
        nz = np.count_nonzero(f)
        if K is not None and nz > K:
            score = f if mode == 'f' else f * g     # g may be the oracle or an estimate
            thr = np.partition(score, -K)[-K]
            f = np.where(score >= thr, f, 0.0)
        active_max = max(active_max, min(nz, K or nz))
        if f.sum() < 1e-18 * P:
            break
    return P, active_max


def occupancy(t):
    return sum(1 for v in t if v != bt.EMPTY)


def depth(t):
    d = m = 0
    for v in t:
        if v == bt.OPEN:
            d += 1
            m = max(m, d)
        elif v == bt.CLOSE:
            d -= 1
    return m


def min_completion(t):
    """Cheap lower estimate of the number of vertices still needed to complete a row-start
    state t (slots 0..L; slot 0 is the kink, empty at row start): every depth-0 piece
    (arc '(' ... ')' or the S..E pair) must be closed above the cut, costing at least
    (distance between its ends + 1) vertices; nested arcs are closed inside their parent
    and cost at least their own span as well.  Missing S or E adds the distance from the
    walk to column 0 / L-1."""
    L = len(t) - 1
    cost = 0
    stack = []
    s_pos = e_pos = None
    for i, v in enumerate(t):
        if v == bt.OPEN:
            stack.append(i)
        elif v == bt.CLOSE:
            j = stack.pop()
            cost += i - j + 1
        elif v == bt.SS:
            s_pos = i
        elif v == bt.EE:
            e_pos = i
    occ = [i for i, v in enumerate(t) if v != bt.EMPTY]
    if s_pos is not None and e_pos is not None:
        cost += abs(e_pos - s_pos) + 1
    else:
        if s_pos is None and occ:
            cost += occ[0]                       # reach column 0 (slot index ~ column + 1)
        if e_pos is None and occ:
            cost += max(0, L - occ[-1])
    return cost


def static_masked_value(tm, x, keep, maxrows=5000):
    """Static pruning: restrict the TM to the states t (at every stage) with keep(t) True.
    This is the TM of a sub-matrix, so the value is a rigorous lower bound on B_L(x) in
    exact arithmetic.  Returns (value, kept fraction of all stage states, kept row states)."""
    stages = tm.stages()
    L = tm.L
    masks = [np.array([1.0 if keep(t) else 0.0 for t in lst]) for lst in tm.lists]
    kept = sum(m.sum() for m in masks) / sum(len(m) for m in masks)
    ws = [st['mult'] * x ** st['deg'] for st in stages]
    f = np.zeros(tm.nstates)
    f[0] = 1.0
    P = 0.0
    for R in range(maxrows):
        c = 0.0
        for k, (st, w) in enumerate(zip(stages, ws)):
            n = st['nout']
            g = np.bincount(st['dst'], w * f[st['src']], minlength=n + 1)
            c += g[n]
            f = g[:n] * masks[(k + 1) % L]
        f = f.copy()
        f[0] = 0.0
        P += c
        if f.sum() < 1e-17 * P and R > 3:
            break
    return P, kept, int(masks[0].sum())


def main():
    L = int(sys.argv[1]) if len(sys.argv) > 1 else 9
    t0 = time.time()
    tm = bt.CellTM(L)
    stages = tm.stages()
    n0 = tm.nstates
    tms = [None, None] + [bt.CellTM(l) for l in range(2, L)] + [tm]
    xr = bt.kesten_root(tms, math.sqrt(2) - 1 + 1e-3)
    F, dF, A = bt.kesten_sum_float(tms, xr)
    B, _, _ = tm.evaluate(xr, rigorous=False, rtol=1e-14)
    ws = [st['mult'] * xr ** st['deg'] for st in stages]
    g = completion_vector(stages, ws, n0, 5000)
    print(f"L={L} states={n0} x_c={xr!r} (mu>={1/xr:.9f}) B_L={B:.12f} A_L={A[L]:.6e} "
          f"F'={dF:.4f} build+root {time.time()-t0:.1f}s", flush=True)
    # equivalent loss in mu if B_L drops by d: dmu = mu^2 * d / F'
    mu = 1 / xr
    for frac in (0.5, 0.3, 0.2, 0.1, 0.05, 0.02, 0.01):
        K = max(1, int(frac * n0))
        line = f"  keep {frac*100:5.1f}% (K={K:6d})"
        for mode in ('f', 'fg'):
            P, am = pruned_value(stages, xr, n0, K, mode, g)
            loss = B - P
            line += f" | {mode:2s}: rel.loss B_L {loss/B:.2e}, loss/A_L {loss/A[L]:.2e}, dmu {mu*mu*loss/dF:.1e}"
        print(line, flush=True)
    print(f"total {time.time()-t0:.1f}s")


if __name__ == '__main__':
    main()
