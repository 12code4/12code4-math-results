"""Decide stochastic order of R3 boundary laws (lattice vs reference) exactly on NC(12).

usage: python3 certify.py lower|upper P QFILE
"""
import sys, os, time, subprocess, math, pickle
from fractions import Fraction as F
import nc
from laws import REGION, boundary_order, lattice_unit_law, ref_unit_law, region_law, read_q, gen_crit, is_nc

HERE = os.path.dirname(os.path.abspath(__file__))
K = 100

def poset():
    pk = os.path.join(HERE, "nc12.pkl")
    if os.path.exists(pk):
        return pickle.load(open(pk, "rb"))
    parts, index, src, dst = nc.build(12)
    pickle.dump((parts, index, list(src), list(dst)), open(pk, "wb"))
    return parts, index, list(src), list(dst)

def run_closure(Wint, src, dst, tag):
    N, M = len(Wint), len(src)
    fin = os.path.join(HERE, "in_%s.txt" % tag); fout = os.path.join(HERE, "out_%s.txt" % tag)
    with open(fin, "w") as f:
        f.write("%d %d\n" % (N, M))
        f.write("\n".join(str(w) for w in Wint)); f.write("\n")
        f.write("\n".join("%d %d" % (a, b) for a, b in zip(src, dst))); f.write("\n")
    subprocess.run([os.path.join(HERE, "flow"), fin, fout], check=True)
    with open(fout) as f:
        hdr = f.readline().split()
        flow, need = int(hdr[1]), int(hdr[3])
        af = [int(f.readline()) for _ in range(M)]
        sf, tf = [], []
        for _ in range(N):
            a, b = f.readline().split(); sf.append(int(a)); tf.append(int(b))
        k = int(f.readline().split()[1])
        cut = [int(f.readline()) for _ in range(k)]
    os.remove(fin); os.remove(fout)
    return flow, need, af, sf, tf, cut

def check_flow(Wint, src, dst, af, sf, tf):
    """exact weak-duality certificate: feasible flow saturating every source arc => sum_U W >= 0 for every closed U."""
    N = len(Wint)
    bal = [0] * N
    for a, b, x in zip(src, dst, af):
        if x < 0: return "negative arc flow"
        bal[a] -= x; bal[b] += x
    for i in range(N):
        need_s = -Wint[i] if Wint[i] < 0 else 0
        cap_t = Wint[i] if Wint[i] > 0 else 0
        if sf[i] != need_s: return "source arc %d not saturated" % i
        if not (0 <= tf[i] <= cap_t): return "sink arc %d over capacity" % i
        if bal[i] + sf[i] - tf[i] != 0: return "conservation fails at %d" % i
    return None

def main(kind, pstr, qfile, tag=None):
    t0 = time.time()
    p = F(pstr)
    q = read_q(qfile)
    d = 1
    for x in q: d = d * x.denominator // math.gcd(d, x.denominator)
    qn = [int(x * d) for x in q]
    g = gen_crit(qn)
    crit = F(g.get((0, 0, 0), 0) - g.get((0, 1, 2), 0), d ** 3)
    print("kind", kind, "p", pstr, "=", p, "q", [str(x) for x in q])
    print("crit = %s (%.6e)" % (crit, float(crit)))
    bnd, internal = boundary_order()
    lu = [lattice_unit_law(z, p) for z in REGION]
    Pl, _ = region_law([(a, l) for a, l, _ in lu], bnd)
    denP = p.denominator ** 36
    assert sum(Pl.values()) == denP
    ru = [ref_unit_law(z, qn) for z in REGION]
    Ql, _ = region_law(ru, bnd)
    denQ = d ** 9
    assert sum(Ql.values()) == denQ
    assert all(is_nc(x) for x in Pl) and all(is_nc(x) for x in Ql)
    print("realised: lattice %d reference %d (%.1fs)" % (len(Pl), len(Ql), time.time() - t0))
    parts, index, src, dst = poset()
    N = len(parts)
    den = denP * denQ
    num = [0] * N   # w = num/den
    for x, v in Pl.items():
        num[index[x]] += (-1 if kind == "lower" else 1) * v * denQ
    for x, v in Ql.items():
        num[index[x]] += (1 if kind == "lower" else -1) * v * denP
    assert sum(num) == 0
    bottom = index[tuple(range(12))]
    Wint = [(n << K) // den for n in num]          # floor(2^K w)
    Wint[bottom] = 1 << (K + 3)
    flow, need, af, sf, tf, cut = run_closure(Wint, src, dst, tag or kind + pstr)
    print("maxflow %d need %d (%.1fs)" % (flow, need, time.time() - t0))
    if flow == need:
        err = check_flow(Wint, src, dst, af, sf, tf)
        if err is None:
            print("RESULT: VERIFIED (exact flow re-check passed; sum_U w >= 2^-%d sum_U W >= 0 for every up-set U)" % K)
            return True, crit
        print("flow check FAILED:", err)
        return None, crit
    # failure witness: residual source side must be an up-set with exact negative weight
    U = set(cut)
    for a, b in zip(src, dst):
        if a in U and b not in U:
            print("cut set not closed!"); return None, crit
    wU = F(sum(num[i] for i in U), den)
    print("RESULT: NOT VERIFIED; witness up-set |U| = %d, exact w(U) = %.6e (%s)" % (len(U), float(wU), "negative" if wU < 0 else "NOT negative"))
    return (False if wU < 0 else None), crit

if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2], sys.argv[3])
