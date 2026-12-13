"""Monte Carlo sanity checks (optional part of the validation).

(1) Coupling test of the domination claim: the true oriented site percolation process from a finite
    interval and the window-k chain are driven by the SAME open/closed variables o(y,t).  We check at
    every step that (i) r_chain >= r_true, and (ii) every truly occupied site x <= r_chain with
    x >= r_chain - 2(k-1) has its window bit = 1 (chain configuration is a superset).
(2) One-step test: sample the chain step from the description directly (open bits) and compare
    the per-state sample mean of dr + h(s') with the exact value from exactref.exact_fast.
"""
import sys
import numpy as np
from fractions import Fraction as F
from exactref import exact_fast

rng = np.random.default_rng(12345)


def coupling_test(k, p, T, width, trials):
    viol = 0; steps = 0; alive_end = 0
    for tr in range(trials):
        X = width + 4 * T * k + 10           # spatial array covers [-X, X]
        off = X
        # true process: initial interval [-width, 0] of the correct parity (t=0: x even)
        occ = np.zeros(2 * X + 1, dtype=bool)
        occ[off - width: off + 1: 2] = True if (width % 2 == 0) else False
        occ[off - width + (width % 2): off + 1: 2] = True
        r_true = 0
        # chain: r = 0, window from the true configuration (= superset with everything below r-2k)
        r = 0
        bits = [bool(occ[off + r - 2 * i]) if r - 2 * i >= -X else True for i in range(k)]
        for t in range(T):
            o = rng.random(2 * X + 1) < p         # o[y+off] = site (y, t+1) open (only parity y+t+1 even used)
            # true step
            new = np.zeros_like(occ)
            new[1:-1] = o[1:-1] & (occ[:-2] | occ[2:])
            new[0] = new[-1] = False
            occ = new
            # chain step
            b = lambda i: True if i >= k else (False if i < 0 else bits[i])
            j = 0
            while True:
                y = r + 1 - 2 * j
                c = bool(o[off + y]) and (b(j - 1) or b(j))
                if c:
                    break
                j += 1
            J = j
            r = r + 1 - 2 * J
            newbits = []
            for i in range(k):
                y = r - 2 * i                        # = old r + 1 - 2(J+i)
                jj = J + i
                newbits.append(bool(o[off + y]) and (b(jj - 1) or b(jj)))
            bits = newbits
            steps += 1
            idx = np.flatnonzero(occ)
            if idx.size == 0:
                break
            r_true = int(idx[-1]) - off
            if r_true > r:
                viol += 1
            for i in range(k):
                x = r - 2 * i
                if -X <= x <= X and occ[off + x] and not bits[i]:
                    viol += 1
            if (x := r_true) and False:
                pass
        if idx.size:
            alive_end += 1
    return viol, steps, alive_end


def one_step_test(k, p, nsamp):
    h = [F(int(rng.integers(-40, 40)), 7) for _ in range(1 << (k - 1))]
    ex = exact_fast(h, k, F(p))
    hf = np.array([float(x) for x in h])
    worst = 0.0
    for s in range(1 << (k - 1)):
        bb = [1] + [(s >> (i - 1)) & 1 for i in range(1, k)]
        b = lambda i: 0 if i < 0 else (bb[i] if i < k else 1)
        L = 6 * k + 60
        q = np.array([p * (b(j - 1) | b(j)) for j in range(L)])
        o = rng.random((nsamp, L)) < q          # c_j directly (open & neighbour-occupied)
        assert o.any(axis=1).all()
        J = o.argmax(axis=1)
        sp = np.zeros(nsamp, dtype=np.int64)
        for i in range(1, k):
            sp |= o[np.arange(nsamp), J + i].astype(np.int64) << (i - 1)
        val = 1 - 2 * J + hf[sp]
        mean = val.mean(); se = val.std() / np.sqrt(nsamp)
        z = (mean - float(ex[s])) / se
        worst = max(worst, abs(z))
    return worst


if __name__ == '__main__':
    for (k, p) in [(3, 0.697), (6, 0.697), (6, 0.80), (10, 0.70)]:
        v, st, al = coupling_test(k, p, T=300, width=200, trials=20)
        print(f'coupling k={k} p={p}: violations={v} over {st} steps; alive at end {al}/20', flush=True)
    for (k, p) in [(3, 0.697), (5, 0.697), (5, 0.3)]:
        z = one_step_test(k, F(45695, 65536) if p == 0.697 else F(p).limit_denominator(1000), 200000)
        print(f'one-step MC k={k} p~{p}: max |z| over states = {z:.2f}', flush=True)
