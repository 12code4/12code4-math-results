"""Series of the referee's own type recursion Psi = x Phi(Psi), total = x * sum_{root types} Phi.
Exact int64 truncated series (counts are small)."""
import sys, time
import numpy as np
from ref1 import Ref, closure

def run(d, N):
    t0 = time.time()
    R = Ref(d); order, idx, _ = closure(R)
    nt = len(order)
    # per type: rows [(arrays for (b,bn))]
    plan = []
    for T in order:
        rows = R.phi_terms(T)
        pr = []
        for row in rows:
            pr.append({(b, bn): np.array([idx[c] for c in cts], dtype=np.int64) for b, grp in row.items() for bn, cts in grp.items()})
        plan.append(pr)
    def mul(a, b):
        r = np.zeros(N + 1, np.int64)
        for p in range(N + 1):
            if a[p]: r[p:] += a[p] * b[:N + 1 - p]
        return r
    Psi = np.zeros((nt, N + 1), np.int64)
    for it in range(N):
        new = np.zeros_like(Psi)
        for t in range(nt):
            st = {0: np.eye(1, N + 1, 0, dtype=np.int64)[0], 1: np.zeros(N + 1, np.int64)}
            for pr in plan[t]:
                ns = {0: np.zeros(N + 1, np.int64), 1: np.zeros(N + 1, np.int64)}
                for (b, bn), ar in pr.items():
                    if not st[b].any(): continue
                    s = Psi[ar].sum(axis=0) if len(ar) else np.zeros(N + 1, np.int64)
                    ns[bn] += mul(st[b], s)
                st = ns
            phi = st[0] + st[1]
            new[t, 1:] = phi[:N]
        Psi = new
    roots = R.root_types()
    tot = sum(Psi[idx[T]] for T in roots)   # each root type is x*Phi(root type)
    print(f"d={d} n<={N} (own type recursion, {nt} types): {tot[1:].tolist()} ({time.time()-t0:.1f}s)", flush=True)

if __name__ == '__main__':
    run(int(sys.argv[1]), int(sys.argv[2]))
