"""Python driver for libwgram.so (wgram.c): build the generalised window grammar,
evaluate Phi / Jacobian products, find the critical point, write certificates.

Spec json: {"window": [[q,s],...], "order": [...6], "rootorder": [...6]}  (see gram_ref.py)
"""
import ctypes, json, os, sys, time, hashlib, tempfile
import numpy as np
import scipy.sparse.linalg as spla

HERE = os.path.dirname(os.path.abspath(__file__))

def spec_text(spec):
    W = spec["window"]
    lines = [str(len(W))] + [f"{q} {s}" for q, s in W]
    lines.append("order " + " ".join(map(str, spec["order"])))
    lines.append("rootorder " + " ".join(map(str, spec["rootorder"])))
    return "\n".join(lines) + "\n"

class WG:
    def __init__(self, spec, verbose=True, threads=4):
        os.environ.setdefault("OMP_NUM_THREADS", str(threads))
        self.lib = ctypes.CDLL(os.path.join(HERE, "libwgram.so"))
        L = self.lib
        dp = ctypes.POINTER(ctypes.c_double)
        L.wg_phi.argtypes = [ctypes.c_double, dp, dp]
        L.wg_jvp.argtypes = [ctypes.c_double, dp, dp, dp]
        L.wg_vjp.argtypes = [ctypes.c_double, dp, dp, dp]
        L.wg_verbose(1 if verbose else 0)
        L.wg_reset()
        self.spec = spec
        fd, fn = tempfile.mkstemp(suffix=".spec"); os.write(fd, spec_text(spec).encode()); os.close(fd)
        t0 = time.time()
        L.wg_load_spec(fn.encode()); os.unlink(fn)
        L.wg_closure(); L.wg_equations()
        info = (ctypes.c_long * 9)(); L.wg_info(info)
        self.NT, self.NY, self.NQ, self.NQT, self.NYT, self.root, self.rounds, self.NCH, self.NXL = list(info)
        self.build_time = time.time() - t0
        self._y = None

    def _p(self, a): return a.ctypes.data_as(ctypes.POINTER(ctypes.c_double))

    def phi(self, x, Y):
        Y = np.ascontiguousarray(Y, dtype=np.float64); out = np.empty(self.NY)
        self.lib.wg_phi(float(x), self._p(Y), self._p(out)); self._y = (x, Y)
        return out

    def jvp(self, x, Y, V):
        V = np.ascontiguousarray(V, dtype=np.float64); out = np.empty(self.NY)
        self.lib.wg_jvp(float(x), self._p(Y), self._p(V), self._p(out)); return out

    def vjp(self, x, Y, U):
        U = np.ascontiguousarray(U, dtype=np.float64); out = np.empty(self.NY)
        self.lib.wg_vjp(float(x), self._p(Y), self._p(U), self._p(out)); return out

    def ykeys(self):
        S = np.empty(self.NY, np.uint64); xi = np.empty(self.NY, np.int32); o = np.empty(self.NY, np.uint64); tid = np.empty(self.NY, np.int32)
        self.lib.wg_ykeys(S.ctypes.data_as(ctypes.c_void_p), xi.ctypes.data_as(ctypes.c_void_p), o.ctypes.data_as(ctypes.c_void_p), tid.ctypes.data_as(ctypes.c_void_p))
        xl = np.zeros(8, np.uint64); self.lib.wg_xl(xl.ctypes.data_as(ctypes.c_void_p))
        return S, xi, o, tid, xl[:self.NXL]

    def export(self):
        qst = np.empty(self.NQ + 1, np.int64); qty = np.empty(self.NQT, np.int32); qtq = np.empty(self.NQT, np.int32)
        yst = np.empty(self.NY + 1, np.int64); ytq = np.empty(self.NYT, np.int32); qlev = np.empty(self.NQ, np.int32)
        v = lambda a: a.ctypes.data_as(ctypes.c_void_p)
        self.lib.wg_export(v(qst), v(qty), v(qtq), v(yst), v(ytq), v(qlev))
        return qst, qty, qtq, yst, ytq, qlev

    # ---------- solvers ----------
    def lfp(self, x, Y0=None, tol=1e-14, maxnewton=60, verbose=False):
        """least fixed point of Y = x F(Y) by Newton-GMRES (warm start allowed if Y0 <= LFP).
        Returns (Y, residual) or (None, None) on divergence."""
        Y = np.zeros(self.NY) if Y0 is None else Y0.copy()
        for _ in range(3):
            Y = self.phi(x, Y)
        for it in range(maxnewton):
            P = self.phi(x, Y); r = P - Y
            rel = np.max(np.abs(r) / np.maximum(Y, 1e-300))
            if verbose: print(f"   newton {it}: max rel residual {rel:.3e}, root {Y[self.root]:.8f}", flush=True)
            if rel < tol:
                return Y, rel
            A = spla.LinearOperator((self.NY, self.NY), matvec=lambda v: v - self.jvp(x, Y, v), dtype=np.float64)
            d, info = spla.gmres(A, r, rtol=1e-10, restart=60, maxiter=50)
            Yn = Y + d
            if not np.all(np.isfinite(Yn)) or Yn.max() > 1e12:
                return None, None
            # keep monotone: Newton iterates of an MSP stay below the LFP; guard against
            # inexact solves by never going below the plain iterate
            Y = np.maximum(Yn, P)
            if it > 40 and rel > 1e-3:
                return None, None
        return None, None

    def specrad(self, x, Y, k=1):
        self.phi(x, Y)
        A = spla.LinearOperator((self.NY, self.NY), matvec=lambda v: self.jvp(x, Y, v), dtype=np.float64)
        vals, vecs = spla.eigs(A, k=k, which='LM', tol=1e-10, maxiter=20000)
        i = np.argmax(np.abs(vals))
        return float(abs(vals[i])), np.real(vecs[:, i])

    def critical(self, lo, hi, reltol=1e-10, verbose=True):
        """bisection on 'LFP exists and spectral radius < 1'. lo must be feasible."""
        Ylo, _ = self.lfp(lo)
        assert Ylo is not None
        while hi - lo > reltol * lo:
            mid = (lo + hi) / 2
            Y, res = self.lfp(mid, Ylo)
            ok = False
            if Y is not None:
                rho, _ = self.specrad(mid, Y)
                ok = rho < 1
            if verbose: print(f"  x={mid:.12f} (1/x={1/mid:.9f}) ok={ok}" + (f" rho={rho:.8f}" if Y is not None else ""), flush=True)
            if ok: lo, Ylo = mid, Y
            else: hi = mid
        return lo, hi, Ylo

def ball(R):
    return [[q, s] for q in range(-R, R + 1) for s in range(-R, R + 1) if (abs(q) + abs(s) + abs(q + s)) // 2 <= R]

def crit_extrap(C, B0=5.75, B1=5.70, tolx=2e-8, verbose=True, maxit=30):
    """Locate x_c using rho(x) at the LFP: near the square-root singularity
    (1-rho)^2 is ~linear in x; secant steps on g=(1-rho)^2, staying below x_c.
    Returns (x_lo feasible, rho there, Y there, x_c estimate, history)."""
    hist = []
    def ev(x, Yw=None):
        Y, res = C.lfp(x, Yw)
        if Y is None:
            return None, None
        rho, _ = C.specrad(x, Y)
        hist.append((x, rho))
        if verbose: print(f"   x={x:.12f} 1/x={1/x:.9f} rho={rho:.10f} root={Y[C.root]:.6f}", flush=True)
        return rho, Y
    xa, xb = 1 / B0, 1 / B1
    ra, Ya = ev(xa); rb, Yb = ev(xb, Ya)
    assert ra is not None and rb is not None and rb < 1
    xbad = None
    for it in range(maxit):
        ga, gb = (1 - ra) ** 2, (1 - rb) ** 2
        xc = xb + gb * (xb - xa) / (ga - gb)
        if xbad is not None:
            xc = min(xc, xbad)
        if abs(xc - xb) < tolx * xb:
            break
        xn = xb + 0.9 * (xc - xb) if xbad is None else (xb + xbad) / 2 if xc >= xbad else xb + 0.9 * (xc - xb)
        rn, Yn = ev(xn, Yb)
        if rn is None or rn >= 1:
            xbad = xn if xbad is None else min(xbad, xn)
            continue
        xa, ra, Ya, xb, rb, Yb = xb, rb, Yb, xn, rn, Yn
    return xb, rb, Yb, xc, hist
