"""Validation of helixcert.c, built from (x,y,z) coordinates only.

1. Layer structure: E = classes of {x-y=0} mod Gamma, Gamma = <(a,a,0),(-c,-c,B)>,
   O = classes of {x-y=1}; internal edges and E-O edges read off from the six Z^3
   neighbours; compared with the conventions (helical join (i,B-1)-(i+c,0),
   E line i ~ O lines i, i-1).
2. Dense M from those coordinate-derived graphs; W = M M^T V (python ints) vs
   `helixcert apply` on random integer V.
3. Brute-force independent-set counts of Z^3/<(a,a,0),(-c,-c,B),T> for
   T = (L,-L,0) [expected tr((MM^T)^L)] and T = (2L,0,0) [expected
   tr((MM^T)^L Pi^L), Pi = line shift], via count_is.
4. Dense power iteration (float64) for small lead cases.
5. Exact max ratio by dense python Fractions vs `helixcert cert` on a vector
   produced by `helixcert power` (vector files SCRATCH/vec_a_B_c.f32).
6. Larger a, P (dense M too big): W_s for sampled states s computed directly from
   the (section-1-validated) rule  O line j avoids E lines j, j+1,  vs helixcert apply.
7. Wide-integer storage paths (sum V >= 2^64 and >= 2^80): W(2^k V) == 2^k W(V).
usage: python3 validate_helix.py BIN_DIR SCRATCH_DIR [sections, e.g. 1234 or 4]
"""
import sys, os, random, subprocess, itertools
from fractions import Fraction
from math import floor
import numpy as np

BIN, SCR = sys.argv[1], sys.argv[2]
SECT = sys.argv[3] if len(sys.argv) > 3 else "1234"   # which sections to run
HC, CNT = os.path.join(BIN, "helixcert"), os.path.join(BIN, "count_is")
NBR = [(1, 0, 0), (-1, 0, 0), (0, 1, 0), (0, -1, 0), (0, 0, 1), (0, 0, -1)]


class Lattice:
    def __init__(self, basis):
        self.g = [tuple(r) for r in basis]
        A = [[Fraction(x) for x in r] + [Fraction(int(i == j)) for j in range(3)] for i, r in enumerate(self.g)]
        for col in range(3):
            piv = next(r for r in range(col, 3) if A[r][col] != 0)
            A[col], A[piv] = A[piv], A[col]
            pv = A[col][col]
            A[col] = [x / pv for x in A[col]]
            for r in range(3):
                if r != col and A[r][col] != 0:
                    f = A[r][col]
                    A[r] = [x - f * y for x, y in zip(A[r], A[col])]
        self.inv = [row[3:] for row in A]          # w = coef . g  <=>  coef = w . inv
        self.det = abs(round(np.linalg.det(np.array(self.g, dtype=float))))

    def red(self, w):
        coef = [sum(Fraction(w[k]) * self.inv[k][i] for k in range(3)) for i in range(3)]
        fl = [floor(c) for c in coef]
        return tuple(w[k] - sum(fl[i] * self.g[i][k] for i in range(3)) for k in range(3))


def add(p, d):
    return (p[0] + d[0], p[1] + d[1], p[2] + d[2])


def masks(B):
    return [m for m in range(1 << B) if m & (m >> 1) == 0]


def layer_data(a, B, c):
    """Coordinate-derived E/O layers.  Third vector (D,-D,0) with 2D > 2 does not
    touch v = 0, 1, so reduction there is reduction mod Gamma."""
    lat = Lattice([(a, a, 0), (-c, -c, B), (7 * a * B + 3, -(7 * a * B + 3), 0)])
    E = {lat.red((i, i, z)): (i, z) for i in range(a) for z in range(B)}
    O = {lat.red((j + 1, j, z)): (j, z) for j in range(a) for z in range(B)}
    assert len(E) == a * B and len(O) == a * B, "layer representatives not distinct"
    Eint, Oint, EO = set(), set(), set()
    for L, Lint, src in ((E, Eint, lambda i, z: (i, i, z)), (O, Oint, lambda j, z: (j + 1, j, z))):
        for (i, z) in L.values():
            p = src(i, z)
            for d in NBR:
                q = lat.red(add(p, d))
                if q in L:
                    Lint.add(frozenset([(i, z), L[q]]))
    for (i, z) in E.values():
        for d in NBR:
            q = lat.red(add((i, i, z), d))
            if q in O:
                EO.add(((i, z), O[q]))
    # expected (conventions of the task)
    exp_int = {frozenset([(i, z), (i, z + 1)]) for i in range(a) for z in range(B - 1)}
    exp_int |= {frozenset([(i, B - 1), ((i + c) % a, 0)]) for i in range(a)}
    exp_EO = {((i, z), (i, z)) for i in range(a) for z in range(B)} | {((i, z), ((i - 1) % a, z)) for i in range(a) for z in range(B)}
    ok = (Eint == exp_int) and (Oint == exp_int) and (EO == exp_EO)
    return ok, Eint, Oint, EO


def dense_M(a, B, c):
    ok, Eint, Oint, EO = layer_data(a, B, c)
    S = masks(B); P = len(S); rank = {m: r for r, m in enumerate(S)}
    bit = lambda i, z: 1 << (i * B + z)
    def indep_sets(internal):
        out = {}
        for tup in itertools.product(range(P), repeat=a):
            sm = 0
            for i, r in enumerate(tup):
                sm |= S[r] << (i * B)
            if all(not ((sm & bit(*e1)) and (sm & bit(*e2))) for e1, e2 in (tuple(e) for e in internal)):
                out[sum(r * P ** i for i, r in enumerate(tup))] = sm
        return out
    Es, Os = indep_sets(Eint), indep_sets(Oint)
    nbrO = {}
    for (e, o) in EO:
        nbrO[e] = nbrO.get(e, 0) | bit(*o)
    Eidx = sorted(Es); Oidx = sorted(Os)
    NE = np.array([_or([nbrO[(i, z)] for i in range(a) for z in range(B) if Es[k] & bit(i, z)]) for k in Eidx], dtype=np.int64)
    Om = np.array([Os[k] for k in Oidx], dtype=np.int64)
    M = ((NE[:, None] & Om[None, :]) == 0).astype(np.int64)
    return ok, P, Eidx, Oidx, M


def _or(xs):
    r = 0
    for x in xs:
        r |= x
    return r


def helix_valid(a, B, c, P):
    S = masks(B)
    v = []
    for k in range(P ** a):
        r = [(k // P ** i) % P for i in range(a)]
        v.append(all(not ((S[r[i]] >> (B - 1)) & 1 and S[r[(i + c) % a]] & 1) for i in range(a)))
    return v


def torus_count(a, B, c, T):
    lat = Lattice([(a, a, 0), (-c, -c, B), T])
    reps = {}
    R = 2 * (a + abs(c) + abs(T[0]) + abs(T[1])) + 2
    for x in range(-R, R):
        for y in range(-R, R):
            for z in range(0, B):
                q = lat.red((x, y, z))
                if q not in reps:
                    reps[q] = len(reps)
    assert len(reps) == lat.det, (len(reps), lat.det)
    edges = set()
    for q, k in reps.items():
        for d in NBR:
            k2 = reps[lat.red(add(q, d))]
            edges.add((min(k, k2), max(k, k2)))
    inp = f"{len(reps)} {len(edges)}\n" + "".join(f"{u} {v}\n" for u, v in edges)
    return int(subprocess.run([CNT], input=inp, capture_output=True, text=True, check=True).stdout), len(reps)


def run_apply(a, B, c, V):
    fin, fout = os.path.join(SCR, "v.u64"), os.path.join(SCR, "w.u128")
    np.array(V, dtype=np.uint64).tofile(fin)
    subprocess.run([HC, "apply", str(a), str(B), str(c), fin, fout], check=True, capture_output=True)
    raw = np.fromfile(fout, dtype=np.uint64).reshape(-1, 2)
    return [int(lo) + (int(hi) << 64) for lo, hi in raw]


def main():
    random.seed(12345)
    if "1" in SECT or "2" in SECT:
        sec12()
    if "3" in SECT:
        sec3()
    if "4" in SECT:
        sec4()
    if "5" in SECT:
        sec5()
    if "6" in SECT:
        sec6()
    if "7" in SECT:
        sec7()


def sec12():
    print("== 1+2: layer structure from coordinates, dense M vs helixcert apply ==")
    for (a, B, c) in [(2, 2, 0), (2, 2, 1), (3, 2, 1), (3, 2, 2), (4, 2, 1), (4, 2, 3), (2, 4, 0), (2, 4, 1),
                      (3, 4, 0), (3, 4, 1), (3, 4, 2), (3, 4, -1), (4, 4, 1), (4, 4, 2), (2, 6, 1), (5, 2, 2), (2, 4, 3)]:
        ok, P, Eidx, Oidx, M = dense_M(a, B, c)
        hv = helix_valid(a, B, c % a, P)
        vset_ok = (set(Eidx) == {k for k in range(P ** a) if hv[k]}) and Eidx == Oidx
        V = [random.randint(1, 1 << 20) if hv[k] else 0 for k in range(P ** a)]
        Vv = np.array([V[k] for k in Eidx], dtype=np.int64)   # W < 2^20 * P^(2a) < 2^63 here
        assert (1 << 20) * P ** (2 * a) < 1 << 63
        Wd = [int(w) for w in M.dot(M.T.dot(Vv))]
        Wc = run_apply(a, B, c, V)
        wok = all(Wc[k] == Wd[j] for j, k in enumerate(Eidx)) and all(Wc[k] == 0 for k in range(P ** a) if not hv[k])
        print(f"(a,B,c)=({a},{B},{c}): layer graph = conventions: {ok}; valid set = helix rule: {vset_ok}; "
              f"#valid={len(Eidx)}; W(C) == W(dense): {wok}")



def sec3():
    print("== 3: torus counts vs traces ==")
    for (a, B, c, Ls) in [(2, 2, 0, [1, 2, 3, 4, 5]), (2, 2, 1, [1, 2, 3, 4, 5]), (3, 2, 1, [1, 2, 3]), (3, 2, 2, [1, 2, 3]),
                          (4, 2, 1, [1, 2, 3]), (4, 2, 2, [1, 2, 3]), (2, 4, 1, [1, 2]), (3, 4, 1, [1, 2]), (3, 4, 2, [1]),
                          (2, 6, 1, [1, 2]), (5, 2, 2, [1, 2])]:
        ok, P, Eidx, Oidx, M = dense_M(a, B, c)
        Mo = M.astype(object)
        A = Mo.dot(Mo.T)
        pos = {k: j for j, k in enumerate(Eidx)}
        def shiftperm(sh):
            Pi = np.zeros((len(Eidx), len(Eidx)), dtype=object)
            for j, k in enumerate(Eidx):
                r = [(k // P ** i) % P for i in range(a)]
                r2 = [r[(i + sh) % a] for i in range(a)]
                Pi[j, pos[sum(x * P ** i for i, x in enumerate(r2))]] = 1
            return Pi
        Ak = np.identity(len(Eidx), dtype=object)
        for L in range(1, max(Ls) + 1):
            Ak = Ak.dot(A)
            if L not in Ls:
                continue
            tr = sum(Ak[i, i] for i in range(len(Eidx)))
            cnt1, n1 = torus_count(a, B, c, (L, -L, 0))
            cnt2, n2 = torus_count(a, B, c, (2 * L, 0, 0))
            trp = sum(Ak.dot(shiftperm(L))[i, i] for i in range(len(Eidx)))
            trm = sum(Ak.dot(shiftperm(-L))[i, i] for i in range(len(Eidx)))
            print(f"(a,B,c)=({a},{B},{c}) L={L}: sites={n1}  #I[T=(L,-L,0)]={cnt1}  tr((MM^T)^L)={tr}  eq={cnt1 == tr}"
                  f" | #I[T=(2L,0,0)]={cnt2}  tr(A^L Pi^+L)={trp} tr(A^L Pi^-L)={trm}  eq={cnt2 == trp and cnt2 == trm}")



def sec4():
    print("== 4: dense power iteration (float64) ==")
    for (a, B, c) in [(4, 4, 0), (4, 4, 1), (4, 4, 2), (2, 8, 1)]:
        ok, P, Eidx, Oidx, M = dense_M(a, B, c)
        Mf = M.astype(np.float64)
        x = np.ones(len(Eidx))
        lam = 0
        for it in range(3000):
            y = Mf.dot(Mf.T.dot(x))
            lam_new = y.max() / x.max() if it == 0 else float(y.dot(x) / x.dot(x))
            x = y / np.linalg.norm(y)
            if abs(lam_new - lam) < 1e-15 * lam_new:
                break
            lam = lam_new
        y = Mf.dot(Mf.T.dot(x))
        lo, hi = (y / x).min(), (y / x).max()
        N2 = 2 * a * B
        print(f"(a,B,c)=({a},{B},{c}): lambda in [{lo:.12f},{hi:.12f}]  lambda^(1/2N) ~ {lam ** (1 / N2):.10f} "
              f"(CW bracket^(1/2N): [{lo ** (1 / N2):.12f},{hi ** (1 / N2):.12f}])")



def sec5():
    print("== 5: exact R, dense Fractions vs helixcert cert ==")
    for (a, B, c) in [(4, 4, 2), (4, 4, 1), (2, 8, 1), (3, 4, 1)]:
        fn = os.path.join(SCR, f"vec_{a}_{B}_{c}.f32")
        if not os.path.exists(fn):
            subprocess.run([HC, "power", str(a), str(B), str(c), "60", fn], check=True, capture_output=True)
        v = np.fromfile(fn, dtype=np.float32)
        ok, P, Eidx, Oidx, M = dense_M(a, B, c)
        Vf = [Fraction(float(v[k])) for k in Eidx]           # exact dyadic values
        den = max(x.denominator for x in Vf)
        Vi = np.array([int(x * den) for x in Vf], dtype=object)
        W = M.astype(object).dot(M.T.astype(object).dot(Vi))
        R = max(Fraction(int(w), int(x)) for w, x in zip(W, Vi))
        arg = min(Eidx[j] for j in range(len(Eidx)) if Fraction(int(W[j]), int(Vi[j])) == R)
        out = subprocess.run([HC, "cert", str(a), str(B), str(c), fn], check=True, capture_output=True, text=True).stdout
        line = next(l for l in out.splitlines() if l.startswith("R (reduced)"))
        num, dd = line.split("=")[1].split("/")
        Rc = Fraction(int(num), int(dd))
        argc = int(next(l for l in out.splitlines() if l.startswith("argmax")).split("index ")[-1].split("=")[0])
        print(f"(a,B,c)=({a},{B},{c}): R(dense) = {R}  R(C) == R(dense): {Rc == R}  argmax equal: {arg == argc}  "
              f"R^(1/2N) ~ {float(R) ** (1 / (2 * a * B)):.12f}")


def sec6():
    print("== 6: sampled W_s by direct enumeration vs helixcert apply ==")
    rng = random.Random(7)
    for (a, B, c) in [(5, 4, 2), (6, 4, 1), (6, 2, 3), (7, 2, 2), (6, 4, 0), (5, 6, 1)]:
        S = masks(B); P = len(S)
        hv = helix_valid(a, B, c % a, P)
        V = [rng.randint(1, 1 << 24) if hv[k] else 0 for k in range(P ** a)]
        Wc = run_apply(a, B, c, V)
        dec = lambda k: [(k // P ** i) % P for i in range(a)]
        enc = lambda r: sum(x * P ** i for i, x in enumerate(r))
        def nbrs(k, side):
            """valid states of the other layer compatible with k.  side='E': k is E, return O states
            (O line j touches E lines j, j+1); side='O': k is O, return E states (E line i touches O lines i, i-1)."""
            r = dec(k)
            if side == "E":
                allowed = [[q for q in range(P) if S[q] & (S[r[j]] | S[r[(j + 1) % a]]) == 0] for j in range(a)]
            else:
                allowed = [[q for q in range(P) if S[q] & (S[r[i]] | S[r[(i - 1) % a]]) == 0] for i in range(a)]
            return [enc(t) for t in itertools.product(*allowed) if hv[enc(t)]]
        Ycache = {}
        def Y(t):
            if t not in Ycache:
                Ycache[t] = sum(V[s2] for s2 in nbrs(t, "O"))
            return Ycache[t]
        valid = [k for k in range(P ** a) if hv[k]]
        # sample states with many occupied sites (few neighbours) plus a few arbitrary ones
        heavy = sorted(valid, key=lambda k: -sum(bin(S[x]).count("1") for x in dec(k)))[:200]
        sample = rng.sample(heavy, 12) + (rng.sample(valid, 3) if P ** a < 300000 else [])
        okk = all(Wc[s0] == sum(Y(t) for t in nbrs(s0, "E")) for s0 in sample)
        inval_ok = all(Wc[k] == 0 for k in range(P ** a) if not hv[k])
        print(f"(a,B,c)=({a},{B},{c}): states={P ** a} sampled={len(sample)} W(C) == direct: {okk}; zero on invalid: {inval_ok}")


def sec7():
    print("== 7: wide Y storage, W(2^k V) == 2^k W(V) ==")
    rng = random.Random(11)
    for (a, B, c, k) in [(4, 4, 2, 41), (5, 6, 1, 42)]:
        S = masks(B); P = len(S)
        hv = helix_valid(a, B, c % a, P)
        V = [rng.randint(1, 1 << 20) if hv[i] else 0 for i in range(P ** a)]
        W1 = run_apply(a, B, c, V)
        W2 = run_apply(a, B, c, [x << k for x in V])
        print(f"(a,B,c)=({a},{B},{c}) k={k}: log2(sum 2^k V) = {(sum(V) << k).bit_length()}; equal: {all(y == (x << k) for x, y in zip(W1, W2))}")


main()
