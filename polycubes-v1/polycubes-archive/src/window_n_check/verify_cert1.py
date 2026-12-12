"""Exact verification of an N1-grammar certificate (JSON, gzip; same format as the N-grammar
certificates: d, x_num, x_den, U_den, types [[K, A]], U_num, root_types, optional 'grammar').
Checks, all with the checker's own N1 rule (n1gram.py):
  U > 0; the 2^{2d} root types (own rule) are listed and equal the file's root_types;
  closure: every child type that can occur under a listed type is listed;
  x*Phi(T) <= U(T) exactly (Python integers) for every listed type.
Optional 2nd argument 'corrupt': lower the U of the type with the largest ratio by 1e-6
relative before checking (must be rejected)."""
import sys, gzip, json, time
from fractions import Fraction
from n1gram import N1, Structure


def main(fn, corrupt=False):
    t0 = time.time()
    with gzip.open(fn, 'rt') as f:
        C = json.load(f)
    d = C['d']; xn = C['x_num']; xd = C['x_den']; Den = C['U_den']; Un = list(C['U_num'])
    print(f"file {fn}: d={d} x={xn}/{xd} = {xn/xd:.13f} (1/x = {xd/xn:.10f}) U_den={Den} "
          f"ntypes={len(C['types'])} other keys={[k for k in C if k not in ('d','x_num','x_den','U_den','types','U_num','root_types')]}",
          flush=True)
    G = N1(d)
    ok = True
    order = []
    for K, A in C['types']:
        T = (K, tuple(A))
        if bin(K).count('1') != len(A):
            print("FAIL: bad type arity", T); ok = False
        order.append(T)
    if len(set(order)) != len(order):
        print(f"FAIL: duplicate types ({len(order)-len(set(order))})"); ok = False
    if len(Un) != len(order):
        print("FAIL: U_num length mismatch"); ok = False
    if not (Den > 0 and xn > 0 and xd > 0):
        print("FAIL: nonpositive denominators/x"); ok = False
    if not all(isinstance(u, int) for u in Un):
        print("FAIL: non-integer U_num"); ok = False
    npos = sum(1 for u in Un if u <= 0)
    print(f"U>0 check: {npos} nonpositive entries; min U = {min(Un)/Den:.3e}, max U = {max(Un)/Den:.6f}", flush=True)
    ok &= npos == 0
    mine_roots = G.root_types()
    idx = {T: i for i, T in enumerate(order)}
    miss_root = [T for T in mine_roots if T not in idx]
    file_roots = set(order[i] for i in C['root_types'])
    print(f"root types: {len(mine_roots)} expected ({len(set(mine_roots))} distinct), {len(miss_root)} missing; "
          f"file root_types set equals mine: {file_roots == set(mine_roots)}", flush=True)
    ok &= not miss_root
    St = Structure(G, types=order)
    print(f"closure: {len(St.missing)} child types missing from the file; keys={St.nkeys} entries={St.E} ({time.time()-t0:.1f}s)", flush=True)
    ok &= not St.missing
    mine = Structure(G)
    extra = set(order) - set(mine.order); lack = set(mine.order) - set(order)
    print(f"compare with my own closure from root types ({mine.nt} types): file has {len(extra)} extra, lacks {len(lack)}", flush=True)
    if not ok:
        print("VERDICT: INVALID (structural)"); return False
    if corrupt:
        S = St.phi_exact(Un)
        best = max(range(len(order)), key=lambda t: Fraction(xn * S[t] * Den, Un[t] * xd * Den ** int(St.m[t])))
        old = Un[best]; Un[best] = old - max(1, old // 10**6)
        print(f"CORRUPTED: U of type #{best} lowered by 1e-6 relative ({old} -> {Un[best]})", flush=True)
    S = St.phi_exact(Un)
    nfail = 0; rmax = rmin = None; argmax = None; fails = []
    for t in range(len(order)):
        m = int(St.m[t])
        # x*Phi(T) <= U(T)  <=>  (xn/xd) * S/Den^m <= Un/Den  <=>  xn*S*Den <= Un*xd*Den^m
        lhs = xn * S[t] * Den
        rhs = Un[t] * xd * Den ** m
        if lhs > rhs:
            nfail += 1; fails.append(t)
        r = Fraction(lhs, rhs)
        if rmax is None or r > rmax:
            rmax, argmax = r, t
        if rmin is None or r < rmin:
            rmin = r
    print(f"inequality x*Phi(T) <= U(T): {nfail} failures out of {len(order)}; max ratio {float(rmax):.12f} "
          f"(type #{argmax}), min ratio {float(rmin):.12f}; slack 1-max = {float(1-rmax):.3e}", flush=True)
    if fails:
        print(f"  first failing types: {fails[:5]}")
    ok &= nfail == 0
    tot = sum(Fraction(Un[idx[T]], Den) for T in set(mine_roots))
    print(f"sum over root types of U = {float(tot):.6f} (bounds the tree GF at x)")
    print(f"VERDICT: {'VALID' if ok else 'INVALID'}  -> growth(a_N1) <= 1/x = {xd/xn:.10f}  ({time.time()-t0:.1f}s)", flush=True)
    return ok


if __name__ == '__main__':
    main(sys.argv[1], corrupt=(len(sys.argv) > 2 and sys.argv[2] == 'corrupt'))
