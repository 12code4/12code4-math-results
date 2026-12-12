"""Exact verification of an N-grammar certificate (JSON, gzip).
Checks: U>0; root types present and equal to file's root_types; closure (every child type
that can occur under any listed type is listed); x*Phi(T) <= U(T) exactly for every type."""
import sys, gzip, json, time
from fractions import Fraction
from ngram import NGrammar


def popcount(m):
    return bin(m).count('1')


def main(fn):
    t0 = time.time()
    with gzip.open(fn, 'rt') as f:
        C = json.load(f)
    d = C['d']; xn = C['x_num']; xd = C['x_den']; Den = C['U_den']; Un = C['U_num']
    print(f"file {fn}: d={d} x={xn}/{xd} = {xn/xd:.12f} (1/x = {xd/xn:.9f}) U_den={Den} ntypes={len(C['types'])}", flush=True)
    G = NGrammar(d)
    ok = True
    order = []
    for K, A in C['types']:
        T = (K, tuple(A))
        if popcount(K) != len(A):
            print("BAD type arity", T); ok = False
        order.append(T)
    index = {T: i for i, T in enumerate(order)}
    if len(index) != len(order):
        print(f"FAIL: duplicate types ({len(order)-len(index)})"); ok = False
    if len(Un) != len(order):
        print("FAIL: U_num length mismatch"); ok = False
    if not (Den > 0 and xn > 0 and xd > 0):
        print("FAIL: nonpositive denominators/x"); ok = False
    npos = sum(1 for u in Un if u <= 0)
    print(f"U>0 check: {npos} nonpositive entries", flush=True)
    ok &= npos == 0
    # root types
    mine_roots = [G.root_type(Kr) for Kr in range(1 << (2 * d))]
    miss_root = [T for T in mine_roots if T not in index]
    file_roots = set(order[i] for i in C['root_types'])
    print(f"root types: {len(mine_roots)} expected, {len(miss_root)} missing; file root_types set equals expected: {file_roots == set(mine_roots)}", flush=True)
    ok &= not miss_root
    # closure
    missing = set()
    for T in order:
        for Ct in G.children_types_all(T):
            if Ct not in index:
                missing.add(Ct)
    print(f"closure: {len(missing)} child types missing from the file ({time.time()-t0:.1f}s)", flush=True)
    ok &= not missing
    myorder, myindex = G.closure(mine_roots)
    extra = set(order) - set(myorder)
    print(f"compare with my reachable set ({len(myorder)} types): file has {len(extra)} extra, lacks {len(set(myorder)-set(order))}", flush=True)
    # exact Phi
    from ngram import eval_exact
    dag = G.build_dag(order, index, strict=False)
    if dag['missing']:
        print("FAIL: DAG hit missing types", len(dag['missing'])); ok = False
    print(f"DAG: nodes={dag['nnodes']} edges={sum(len(v[0]) for v in dag['layers'].values())} ({time.time()-t0:.1f}s)", flush=True)
    S = eval_exact(dag, Un)
    nfail = 0; rmax = None; rmin = None; argmax = None
    for t, T in enumerate(order):
        m = popcount(T[0])
        lhs = xn * S[t] * Den            # x*Phi*Den^{m+1}*xd... see below
        rhs = Un[t] * xd * Den ** m
        # x*Phi(T) <= U(T)  <=>  (xn/xd) * S/Den^m <= Un/Den  <=>  xn*S*Den <= Un*xd*Den^m
        if lhs > rhs:
            nfail += 1
        r = Fraction(lhs, rhs)
        if rmax is None or r > rmax:
            rmax, argmax = r, t
        if rmin is None or r < rmin:
            rmin = r
    print(f"inequality x*Phi(T) <= U(T): {nfail} failures out of {len(order)}; max ratio {float(rmax):.10f} (type #{argmax} {order[argmax]}), min ratio {float(rmin):.10f}", flush=True)
    ok &= nfail == 0
    tot = sum(Fraction(Un[i], Den) for i in set(index[T] for T in mine_roots if T in index))
    print(f"total GF at x <= sum of root-type U = {float(tot):.6f}")
    print(f"VERDICT: {'VALID' if ok else 'INVALID'}  -> growth(a_N) <= 1/x = {xd/xn:.9f}  ({time.time()-t0:.1f}s)", flush=True)


if __name__ == '__main__':
    main(sys.argv[1])
