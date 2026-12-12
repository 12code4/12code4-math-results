"""Stand-alone exact verifier for window-check certificates.

Recomputes everything from the certificate's type list with exact rationals (fmpq):
 1. the root types are exactly (K_r, A^root) for all K_r subset D;
 2. every child type produced by the recursion of every listed type is listed (closure);
 3. x * Phi(U)[t] <= U[t] for every type t, with Phi evaluated by a plain DP over the set of
    grandchild cells (no pruning, no shared slot structure with grammar.py).
Usage: python3 verify_cert.py results/window-check-cert-d3.json.gz
"""
import sys, gzip, json, time
from flint import fmpq
from common import dirs, add


def main(path):
    t0 = time.time()
    cert = json.load(gzip.open(path, "rt"))
    d = cert["d"]
    D = dirs(d)
    nd = len(D)
    O = tuple([0] * d)
    x = fmpq(cert["x"])
    types = [(K, tuple(A)) for K, A in cert["types"]]
    U = [fmpq(u) for u in cert["U"]]
    tid = {t: i for i, t in enumerate(types)}
    assert len(tid) == len(types)

    def bl(m):
        return [i for i in range(nd) if m >> i & 1]

    def allowed(y, P):
        blocked = set(P)
        for p in P:
            for s in D:
                blocked.add(add(p, s))
        m = 0
        for t in range(nd):
            if add(y, D[t]) not in blocked:
                m |= 1 << t
        return m

    # 1. root types
    roots = []
    for K in range(1 << nd):
        Ks = bl(K)
        A = tuple(allowed(D[f], [O] + [D[h] for h in Ks if h < f]) for f in Ks)
        roots.append((K, A))
    for r in roots:
        assert r in tid, "root type missing"
    root_ids = [tid[r] for r in roots]
    assert sorted(root_ids) == sorted(cert["root_type_ids"])

    # 2 + 3. closure and supersolution
    worst = fmpq(0)
    for ti, (K, A) in enumerate(types):
        Ks = bl(K)
        assert len(A) == len(Ks)
        base = [O] + [D[z] for z in Ks]
        states = {frozenset(): fmpq(1)}
        for z, Az in zip(Ks, A):
            new = {}
            zs = D[z]
            for C, val in states.items():
                # all subsets S of Az, in D-order
                Az_l = bl(Az)
                for mask in range(1 << len(Az_l)):
                    S = [Az_l[i] for i in range(len(Az_l)) if mask >> i & 1]
                    P = base + [zs] + list(C)
                    Aw = []
                    for w in S:
                        y = add(zs, D[w])
                        Aw.append(allowed(y, P))
                        P = P + [y]
                    ct = (sum(1 << w for w in S), tuple(Aw))
                    assert ct in tid, f"closure fails at type {ti}"
                    Cn = C | frozenset(add(zs, D[w]) for w in S)
                    new[Cn] = new.get(Cn, fmpq(0)) + val * U[tid[ct]]
            states = new
        ph = sum(states.values(), fmpq(0))
        lhs = x * ph
        assert U[ti] > 0
        assert lhs <= U[ti], f"supersolution fails at type {ti}"
        r = lhs / U[ti]
        if r > worst:
            worst = r
    tot = sum((U[i] for i in root_ids), fmpq(0))
    print(f"{path}: d={d}, {len(types)} types, closure OK, x*Phi(U) <= U OK (max ratio {float(worst):.12f}), "
          f"x = {x} (1/x = {float(1/x):.8f}), total GF(x) <= {float(tot):.6f}, {time.time()-t0:.1f}s")


if __name__ == "__main__":
    for p in sys.argv[1:]:
        main(p)
