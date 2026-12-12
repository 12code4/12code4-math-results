"""Checker's own estimate of the growth rate of the grammar itself (floats;
evidence only, nothing rigorous).  The tree generating functions solve
T_tau = x * sum_{C subset S(tau)} prod_{c in C} T_type(c); the iteration from 0
converges iff x is below the critical point x_c, and the grammar's growth rate
is 1/x_c.  A certificate value 1/x_cert must satisfy 1/x_cert >= 1/x_c.
Usage: python3 grammar_rate2.py ../../results/certs-d2-12.json [dmax]"""
import sys, json, time
from fractions import Fraction
import numpy as np
from grammar2 import reachable_types, child_types, subsets


def system(d):
    root, types = reachable_types(d)
    types = list(types)
    idx = {t: i for i, t in enumerate(types)}
    n = len(types)
    maxk = 2 * d - 1
    kids, owner = [], []
    for (e, S) in types:
        for C in subsets(S):
            row = [idx[t] for t in child_types(d, e, S, C)]
            kids.append(row + [n] * (max(maxk, d) - len(row)))
            owner.append(idx[(e, S)])
    return n, np.array(kids), np.array(owner), idx[root]


def converges(x, n, kids, owner, iters=200000):
    T = np.zeros(n + 1)
    T[n] = 1.0
    for it in range(iters):
        prod = T[kids].prod(axis=1)
        new = x * np.bincount(owner, weights=prod, minlength=n)
        if not np.isfinite(new).all() or new.max() > 1e6:
            return False
        delta = np.abs(new - T[:n]).max()
        T[:n] = new
        if delta < 1e-15:
            return True
    return False      # not converged: treat as above critical (conservative for a lower estimate of x_c)


if __name__ == "__main__":
    certs = {c["d"]: c for c in json.load(open(sys.argv[1]))}
    dmax = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    for d in range(2, dmax + 1):
        t0 = time.time()
        n, kids, owner, root = system(d)
        lo, hi = 1.0 / (2 * d * np.e), 1.0 / (2 * d - 4 + 0.5)      # lo converges, hi diverges
        assert converges(lo, n, kids, owner) and not converges(hi, n, kids, owner)
        for _ in range(26):
            mid = (lo + hi) / 2
            if converges(mid, n, kids, owner):
                lo = mid
            else:
                hi = mid
        cert = float(Fraction(certs[d]["bound_1_over_x"]))
        print(f"d={d}: {n} types; grammar growth rate in [{1/hi:.5f}, {1/lo:.5f}] (floats);  certificate {cert:.6f};  "
              f"certificate >= grammar rate: {cert >= 1/hi}  ({time.time()-t0:.0f} s)")
