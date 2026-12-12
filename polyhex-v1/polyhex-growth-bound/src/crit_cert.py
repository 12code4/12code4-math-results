"""Critical point (secant on (1-rho)^2, staying below x*) and exact certificate for a
large window-grammar spec, using libwgram.so.  Float work only locates x*; the bound is
established solely by the exact checker ./wgram run at the end.

usage: python3 crit_cert.py NAME SPEC.json B_lo_guess B_hi_guess [slack_min]
  B_lo_guess < B_hi_guess: two growth values known to be ABOVE the critical growth
  (x = 1/B feasible); e.g. 5.4948 5.70.
"""
import sys, os, json, time, math, hashlib, subprocess, resource
from fractions import Fraction
import numpy as np
import scipy.sparse.linalg as spla
import wgram

def lfp_ff(C, x, Y0, maxnewton=25, tol=1e-15, log=print):
    """Newton-GMRES from a warm start below the LFP; fail fast if no convergence."""
    Y = Y0.copy()
    prev = math.inf
    for it in range(maxnewton):
        P = C.phi(x, Y); r = P - Y
        rel = float(np.max(np.abs(r) / np.maximum(Y, 1e-300)))
        if rel < tol:
            return Y, rel
        if it >= 6 and rel > 0.5 * prev and rel > 1e-8:
            log(f"     no convergence at x={x:.12f} (newton {it}, rel {rel:.2e})"); return None, None
        prev = rel
        A = spla.LinearOperator((C.NY, C.NY), matvec=lambda v: v - C.jvp(x, Y, v), dtype=np.float64)
        d, info = spla.gmres(A, r, rtol=1e-11, restart=80, maxiter=6)
        Yn = Y + d
        if not np.all(np.isfinite(Yn)) or Yn.max() > 1e9:
            log(f"     diverged at x={x:.12f}"); return None, None
        Y = np.maximum(Yn, P)
    return (Y, rel) if rel < 1e-12 else (None, None)

def main():
    name, specfn = sys.argv[1], sys.argv[2]
    Ba, Bb = float(sys.argv[3]), float(sys.argv[4])
    slack_min = float(sys.argv[5]) if len(sys.argv) > 5 else 3e-6
    t0 = time.time()
    def log(s): print(f"[{time.time()-t0:7.1f}s] {s}", flush=True)
    spec = json.load(open(specfn))
    C = wgram.WG(spec, verbose=False)
    log(f"{name}: cells {len(spec['window'])}, order {spec['order']}; types {C.NT}, Y-vars {C.NY}, exit regions {C.NXL-1}, "
        f"Q-vars {C.NQ}, Q-terms {C.NQT}, Y-terms {C.NYT}, build {C.build_time:.1f}s")
    pts = []
    def ev(x, Yw):
        Y, res = lfp_ff(C, x, Yw, log=log)
        if Y is None: return None, None
        rho, _ = C.specrad(x, Y)
        log(f"   x={x:.12f} 1/x={1/x:.9f} rho={rho:.10f} y_root={Y[C.root]:.6f} res={res:.1e}")
        pts.append((x, rho)); return rho, Y
    Y0, _ = C.lfp(1 / Bb); assert Y0 is not None
    xa, xb = 1 / Bb, 1 / Ba
    ra, Ya = ev(xa, Y0); rb, Yb = ev(xb, Ya)
    assert rb is not None
    xbad = math.inf
    for it in range(12):
        ga, gb = (1 - ra) ** 2, (1 - rb) ** 2
        xc = xb + gb * (xb - xa) / (ga - gb)
        log(f"  secant estimate 1/x* = {1/xc:.9f} (gap {(xc-xb)/xb:.2e})")
        if (xc - xb) / xb < 1e-6:
            break
        xn = min(xb + 0.8 * (xc - xb), (xb + xbad) / 2)
        rn, Yn = ev(xn, Yb)
        if rn is None or rn >= 1:
            xbad = min(xbad, xn); continue
        xa, ra, Ya, xb, rb, Yb = xb, rb, Yb, xn, rn, Yn
    xc = min(xc, xbad)
    log(f"feasible x_f = {xb:.12f} (1/x_f = {1/xb:.9f}, rho {rb:.8f}); estimate 1/x* = {1/xc:.9f}")
    # bound: smallest 4-decimal B with comfortable slack at some feasible x1 <= x_f
    B = Fraction(math.ceil(1 / xc * 1e4), 10 ** 4)
    while True:
        x0 = 1 / B
        if float(x0) < xb and 1 - float(x0) / xb >= slack_min:
            x1, Y1 = xb, Yb; break
        if float(x0) < xc * (1 - 2 * slack_min):
            x1 = float(x0) + 0.6 * (xc - float(x0))
            Y1, _ = lfp_ff(C, x1, Yb, log=log)
            if Y1 is not None:
                break
        B += Fraction(1, 10 ** 4)
    Bs = f"{float(B):.4f}"
    log(f"bound B = {Bs}, x0 = {x0}, x1 = {x1:.12f} (1/x1 = {1/x1:.9f}), expected slack 1-x0/x1 = {1-float(x0)/x1:.2e}")
    K = int(os.environ.get("CERT_K", "100"))
    np.save(os.path.join(os.environ.get("TMPDIR", "/tmp"), f"{name}_y.npy"), Y1)
    assert Y1.min() > 0 and Y1.max() < 128
    num = [int(float(y) * 2.0 ** K) + 2 for y in Y1]     # y*2^K is an exact integer-valued double here
    S, xi, o, tid, xl = C.ykeys()
    log(f"y range [{Y1.min():.3e}, {Y1.max():.3e}], y_root {Y1[C.root]:.6f}")
    rd = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
    sp = os.path.join(rd, f"{name}.spec"); open(sp, "w").write(wgram.spec_text(spec))
    cf = os.path.join(rd, f"cert_{name}_{Bs}.txt")
    with open(cf, "w") as f:
        f.write(f"# polyhex window-grammar supersolution; spec {name}.spec (cells indexed in listed order, bit i = cell i)\n")
        f.write(f"# lines: S X o num  (hex masks: entry state, exit region (0 = root), exit state); y = num / 2^K\n")
        f.write(f"# claim: y_v >= x0 * F_v(y) for every Y-variable of the grammar closure  =>  lambda_hex <= {Bs}\n")
        f.write(f"x0 {x0.numerator}/{x0.denominator}\nK {K}\nNY {C.NY}\n")
        f.write("".join(f"{int(S[v]):x} {int(xl[xi[v]]):x} {int(o[v]):x} {num[v]}\n" for v in range(C.NY)))
    h = hashlib.sha256(open(cf, "rb").read()).hexdigest(); hs = hashlib.sha256(open(sp, "rb").read()).hexdigest()
    log(f"wrote {os.path.relpath(cf)} sha256 {h}; spec sha256 {hs}")
    log(f"driver max RSS {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6:.2f} GB")
    del C
    t1 = time.time()
    r = subprocess.run([os.path.join(os.path.dirname(os.path.abspath(__file__)), "wgram"), sp, cf], capture_output=True, text=True)
    print(r.stdout.strip())
    log(f"checker exit {r.returncode}, {time.time()-t1:.1f}s, checker max RSS {resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/1e6:.2f} GB")
    log("points (x, rho): " + "; ".join(f"{1/x:.9f}:{r:.8f}" for x, r in pts))

if __name__ == "__main__":
    main()
