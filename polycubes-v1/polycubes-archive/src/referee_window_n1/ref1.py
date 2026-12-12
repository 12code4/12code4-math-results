"""Referee's own N1-grammar type system and exact certificate check (written from the rule only).
Geometry is done with explicit integer coordinate tuples and explicit closed neighbourhoods.
Direction s: axis s//2, sign + if s even else -.  Children are queued in increasing s.
Type of a node u = (K, A): K = child mask of u; A[j] = allowed child mask of the j-th child of u.
"""
import sys, gzip, json, time
from fractions import Fraction

def make(d):
    D = 2 * d
    E = []
    for s in range(D):
        v = [0] * d; v[s // 2] = 1 if s % 2 == 0 else -1; E.append(tuple(v))
    return D, E

def add(a, b): return tuple(p + q for p, q in zip(a, b))

def nbhd(P, E):
    out = set()
    for p in P:
        out.add(p)
        for e in E: out.add(add(p, e))
    return out

def allowed(x, P, D, E):
    N = nbhd(P, E)
    m = 0
    for s in range(D):
        if add(x, E[s]) not in N: m |= 1 << s
    return m

def bitl(m): return [s for s in range(m.bit_length()) if m >> s & 1]

class Ref:
    def __init__(self, d):
        self.d = d; self.D, self.E = make(d); self.O = tuple([0] * d)
        self.memo = {}

    def root_types(self):
        D, E, O = self.D, self.E, self.O
        out = []
        for Kr in range(1 << D):
            ks = bitl(Kr); A = []
            for i, k in enumerate(ks):
                P = [O] + [E[k2] for k2 in ks[:i]]      # root rule: {r} u earlier root children
                A.append(allowed(E[k], P, D, E))
            out.append((Kr, tuple(A)))
        return out

    def child_options(self, T, i, b):
        """list of (S, child type of c_i) for all S subset A_i, given cousin flag b."""
        K, A = T; ks = bitl(K)
        key = (K, i, b, A[i])
        r = self.memo.get(key)
        if r is not None: return r
        D, E, O = self.D, self.E, self.O
        c = E[ks[i]]
        base = [O] + [E[k] for k in ks]                  # v and ch(v) (w included)
        if b:
            base.append(add(E[ks[i - 1]], E[ks[i]]))     # cousin: child of preceding sibling in direction z
        r = []
        Ai = A[i]
        Nb = nbhd(base, E)
        a0 = {}; sb = {}
        for t in bitl(Ai):
            x = add(c, E[t])
            a0[t] = sum(1 << s for s in range(D) if add(x, E[s]) not in Nb)
            for t2 in bitl(Ai):
                if t2 < t:   # earlier child c+e_t2 of w: blocks N[c+e_t2] (explicit set)
                    Ns = nbhd([add(c, E[t2])], E)
                    sb[t, t2] = sum(1 << s for s in range(D) if add(x, E[s]) in Ns)
        S = Ai
        while True:
            ts = bitl(S); al = []
            for j, t in enumerate(ts):
                m = a0[t]
                for t2 in ts[:j]: m &= ~sb[t, t2]
                al.append(m)
            r.append((S, (S, tuple(al))))
            if S == 0: break
            S = (S - 1) & Ai
        self.memo[key] = r
        return r

    def phi_terms(self, T):
        """yields, for the DP: per position i, per b in {0,1}: dict b' -> list of child types."""
        K, A = T; ks = bitl(K); m = len(ks); res = []
        for i in range(m):
            row = {}
            for b in (0, 1):
                if b == 1 and (i == 0 or not (A[i - 1] >> ks[i] & 1)): continue  # cousin bit impossible
                opts = self.child_options(T, i, b)
                grp = {0: [], 1: []}
                for S, ct in opts:
                    bn = (S >> ks[i + 1] & 1) if i + 1 < m else 0
                    grp[bn].append(ct)
                row[b] = grp
            res.append(row)
        return res

def closure(R):
    order = []; idx = {}
    for T in R.root_types():
        if T not in idx: idx[T] = len(order); order.append(T)
    q = 0; nopts = 0
    while q < len(order):
        T = order[q]; q += 1
        for row in R.phi_terms(T):
            for b, grp in row.items():
                for bn, cts in grp.items():
                    for ct in cts:
                        nopts += 1
                        if ct not in idx: idx[ct] = len(order); order.append(ct)
    return order, idx, nopts

def phi_num(R, T, U, Den):
    """exact numerator N with Phi(T) = N / Den^m, U given as dict type->numerator.
    DP over positions; state = cousin bit for the next child (b_{i+1} = [k_{i+1} in S_i])."""
    rows = R.phi_terms(T)
    st = {0: 1, 1: 0}
    for row in rows:
        ns = {0: 0, 1: 0}
        for b, val in st.items():
            if val == 0: continue
            grp = row[b]  # KeyError here would mean a reachable b=1 was skipped
            for bn, cts in grp.items():
                s = 0
                for ct in cts: s += U[ct]
                ns[bn] += val * s
        st = ns
    return st[0] + st[1]   # after the last child only bn=0 is produced

def main(d, fn):
    t0 = time.time()
    R = Ref(d)
    order, idx, nopts = closure(R)
    print(f"d={d}: my closure {len(order)} types, {nopts} (T,i,b,S) options, memo keys {len(R.memo)} ({time.time()-t0:.1f}s)", flush=True)
    if fn is None: return
    C = json.load(gzip.open(fn, 'rt'))
    assert C['d'] == d
    xn, xd, Den = C['x_num'], C['x_den'], C['U_den']
    U = {}
    for (K, A), u in zip(C['types'], C['U_num']):
        U[(K, tuple(A))] = u
    miss = [T for T in order if T not in U]
    print(f"file {fn}: x={xn}/{xd} (1/x={xd/xn:.10f}), {len(U)} types; my types missing from file: {len(miss)}", flush=True)
    assert not miss
    assert all(isinstance(U[T], int) and U[T] > 0 for T in order)
    nf = 0; rmax = Fraction(0)
    for T in order:
        m = bin(T[0]).count('1')
        N = phi_num(R, T, U, Den)
        lhs = xn * N * Den; rhs = U[T] * xd * Den ** m
        if lhs > rhs: nf += 1
        r = Fraction(lhs, rhs)
        if r > rmax: rmax = r
    tot = sum(Fraction(U[T], Den) for T in set(R.root_types()))
    print(f"x*Phi(T) <= U(T): {nf} failures over my {len(order)} types; max ratio {float(rmax):.12f}; "
          f"sum_root U = {float(tot):.6f}; VERDICT {'VALID' if nf == 0 else 'INVALID'} ({time.time()-t0:.1f}s)", flush=True)

if __name__ == '__main__':
    main(int(sys.argv[1]), sys.argv[2] if len(sys.argv) > 2 else None)
