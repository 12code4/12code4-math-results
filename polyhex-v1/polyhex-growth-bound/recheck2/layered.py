"""Scalable numerics for the second-implementation grammar (used for R=3; cross-checked on R=2).
The system Y_(t,o) = x * F_(t,o)(Y) is stored as a layered DAG per type (the
in-node child-by-child automaton), evaluated with numpy; Jacobian-vector
products by forward-mode differentiation; LFP by Newton-GMRES from 0."""
import sys, time, pickle, os, argparse
import numpy as np
from scipy.sparse.linalg import LinearOperator, gmres
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from hexgram import Grammar, closure

def build(R):
    G = Grammar(R)
    pk = os.path.join(os.path.dirname(os.path.abspath(__file__)), f'types_R{R}.pkl')
    if os.path.exists(pk):
        types = pickle.load(open(pk, 'rb')); G.build_tables()
    else:
        types, _ = closure(G, verbose=False); pickle.dump(types, open(pk, 'wb'))
    vid = {}
    for t in sorted(types):
        for o in sorted(types[t]):
            vid[(t, o)] = len(vid)
    nv = len(vid)
    L = max(len(G.allowed(t)) for t in types)
    layers = []
    cur = {}
    for t in types:
        cur[(t, t | G.Nall)] = len(cur)
    n0 = len(cur)
    for j in range(L):
        nxt = {}; frm = []; to = []; var = []
        for (t, Sv), i in cur.items():
            al = G.allowed(t)
            k = nxt.setdefault((t, Sv), len(nxt)); frm.append(i); to.append(k); var.append(nv)
            if j < len(al):
                d = al[j]; ct = G.entry(Sv, d)
                for o in types[ct]:
                    k = nxt.setdefault((t, Sv | G.backmap(o, d)), len(nxt))
                    frm.append(i); to.append(k); var.append(vid[(ct, o)])
        layers.append((np.array(frm), np.array(to), np.array(var), len(nxt)))
        cur = nxt
    outvar = np.empty(len(cur), dtype=np.int64)
    for (t, Sv), i in cur.items():
        outvar[i] = vid[(t, G.restrict(Sv))]
    return G, types, vid, nv, n0, layers, outvar

class System:
    def __init__(self, R):
        t0 = time.time()
        self.G, self.types, self.vid, self.nv, self.n0, self.layers, self.outvar = build(R)
        self.nedges = sum(len(l[0]) for l in self.layers)
        print(f"R={R}: types={len(self.types)} variables={self.nv} DAG edges={self.nedges} (build {time.time()-t0:.1f}s)", flush=True)
    def F(self, y):
        ye = np.append(y, 1.0); val = np.ones(self.n0)
        for frm, to, var, n in self.layers:
            val = np.bincount(to, val[frm] * ye[var], minlength=n)
        return np.bincount(self.outvar, val, minlength=self.nv)
    def FJ(self, y, v):
        ye = np.append(y, 1.0); de = np.append(v, 0.0)
        val = np.ones(self.n0); dv = np.zeros(self.n0)
        for frm, to, var, n in self.layers:
            a = val[frm]; b = dv[frm]
            val, dv = (np.bincount(to, a * ye[var], minlength=n),
                       np.bincount(to, b * ye[var] + a * de[var], minlength=n))
        return np.bincount(self.outvar, dv, minlength=self.nv)
    def lfp(self, x, tol=1e-13, maxit=100, verbose=False):
        y = np.zeros(self.nv)
        for it in range(maxit):
            r = x * self.F(y) - y
            res = np.max(np.abs(r) / (1 + y))
            if verbose: print(f"    newton it {it} res {res:.3e} ymax {y.max():.3e}", flush=True)
            if res < tol: return y
            if not np.isfinite(res) or y.max() > 1e10: return None
            A = LinearOperator((self.nv, self.nv), matvec=lambda v: v - x * self.FJ(y, v))
            dy, info = gmres(A, r, rtol=1e-12, restart=200, maxiter=50)
            if info != 0 and it > 40: return None
            y = y + dy
            if np.any(y < -1e-9): return None
        return None
    def rho(self, x, y, iters=3000):
        v = np.ones(self.nv); lam = 0
        for i in range(iters):
            w = x * self.FJ(y, v); lam_new = w.max() / v.max() if v.max() > 0 else 0
            v = w / w.max()
            if i > 50 and abs(lam_new - lam) < 1e-12: break
            lam = lam_new
        return lam_new

if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('--R', type=int, default=3)
    ap.add_argument('--xlo', type=float, default=0.15); ap.add_argument('--xhi', type=float, default=0.2)
    ap.add_argument('--bis', type=int, default=40)
    a = ap.parse_args()
    S = System(a.R)
    t0 = time.time()
    lo, hi = a.xlo, a.xhi
    assert S.lfp(lo) is not None
    for _ in range(a.bis):
        mid = (lo + hi) / 2
        ok = S.lfp(mid) is not None
        if ok: lo = mid
        else: hi = mid
        print(f"  bisect x={mid:.12f} (1/x={1/mid:.9f}) LFP {'exists' if ok else 'none'}  [{time.time()-t0:.0f}s]", flush=True)
    print(f"bisection: x_c in [{lo:.12f},{hi:.12f}] => growth in [{1/hi:.9f},{1/lo:.9f}]")
    # rho-based extrapolation: (1-rho)^2 ~ c (x_c - x)
    pts = []
    for f in [8e-5, 4e-5, 2e-5, 1e-5, 5e-6]:
        x = lo * (1 - f); y = S.lfp(x)
        if y is None: continue
        r = S.rho(x, y); pts.append((x, r)); print(f"  x={x:.12f} rho={r:.9f}", flush=True)
    X = np.array([p[0] for p in pts]); Y = (1 - np.array([p[1] for p in pts])) ** 2
    cf = np.polyfit(X - lo, Y, 2); rts = np.roots(cf); xc = lo + min(r.real for r in rts if abs(r.imag) < 1e-30 and r.real > -1e-3)
    print(f"extrapolated x_c = {xc:.12f}, growth = {1/xc:.9f}  (total {time.time()-t0:.0f}s)")
