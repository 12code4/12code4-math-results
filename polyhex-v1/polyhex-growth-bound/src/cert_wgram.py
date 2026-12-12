"""Critical value, root series and exact certificate for a window-grammar spec (wgram.c).

usage: python3 cert_wgram.py NAME SPEC.json BOUND [N_series [Bmin Bmax]]
  BOUND: decimal string, x0 = 1/BOUND exactly (e.g. 5.6334 -> x0 = 10000/56334).
Writes ../results/<NAME>.spec, ../results/cert_<NAME>_<BOUND>.txt and runs the exact
checker ./wgram (gcc -O2 -fopenmp -DWGRAM_MAIN -o wgram wgram.c) on it.
"""
import sys, json, time, hashlib, subprocess, os
from fractions import Fraction
import numpy as np
import wgram

def series(C, N):
    """root series g(1..N) of the grammar, exact integers (object arrays)."""
    qst, qty, qtq, yst, ytq, qlev = C.export()
    Y = np.zeros((C.NY, N + 1), dtype=object); Y[:] = 0
    for _ in range(N):
        Q = [None] * C.NQ
        for q in range(C.NQ):
            s = np.zeros(N + 1, dtype=object); s[:] = 0
            for i in range(qst[q], qst[q + 1]):
                a, b = qty[i], qtq[i]
                if b < 0: s = s + Y[a]
                else: s = s + np.convolve(Y[a], Q[b])[:N + 1]
            Q[q] = s
        Yn = np.zeros((C.NY, N + 1), dtype=object); Yn[:] = 0
        for v in range(C.NY):
            s = np.zeros(N + 1, dtype=object); s[:] = 0
            for i in range(yst[v], yst[v + 1]):
                b = ytq[i]
                if b < 0: s[0] += 1
                else: s = s + Q[b]
            Yn[v, 1:] = s[:N]          # times x
        Y = Yn
    return [int(c) for c in Y[C.root, 1:]]

def main():
    name, specfn, bound = sys.argv[1], sys.argv[2], sys.argv[3]
    N = int(sys.argv[4]) if len(sys.argv) > 4 else 10
    Bmin, Bmax = (float(sys.argv[5]), float(sys.argv[6])) if len(sys.argv) > 6 else (5.55, 5.80)
    t0 = time.time()
    spec = json.load(open(specfn))
    C = wgram.WG(spec, verbose=False)
    print(f"{name}: cells {len(spec['window'])}, order {spec['order']}, rootorder {spec['rootorder']}")
    print(f"types {C.NT}, Y-vars {C.NY}, exit regions {C.NXL-1}, Q-vars {C.NQ}, Q-terms {C.NQT}, Y-terms {C.NYT}, build {C.build_time:.2f}s")
    if N > 0:
        g = series(C, N)
        print(f"root series g(1..{N}) = {g}  ({time.time()-t0:.0f}s)")
    B = Fraction(bound); x0 = 1 / B
    lo, hi, _ = C.critical(1 / Bmax, 1 / Bmin, reltol=float(os.environ.get('CRIT_RELTOL', '1e-10')), verbose=bool(os.environ.get('CRIT_VERBOSE')))
    print(f"critical growth 1/x* in [{1/hi:.9f}, {1/lo:.9f}]  ({time.time()-t0:.0f}s)", flush=True)
    if not float(x0) < lo:
        print("bound not above critical value: no certificate"); return
    x1 = (float(x0) + lo) / 2
    Y, res = C.lfp(x1, tol=1e-15)
    if Y is None:
        Y, res = C.lfp(x1, tol=1e-13)
    assert Y is not None
    print(f"LFP at x1 = {x1:.12f} (1/x1 = {1/x1:.9f}), residual {res:.2e}, y_root {Y[C.root]:.6f}, y range [{Y.min():.3e}, {Y.max():.3e}]")
    C.phi(x1, Y)
    K = 40
    num = [int(np.ceil(y * 2.0 ** K)) + 2 for y in Y]
    S, xi, o, tid, xl = C.ykeys()
    res_dir = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "results")
    sp = os.path.join(res_dir, f"{name}.spec")
    open(sp, "w").write(wgram.spec_text(spec))
    cf = os.path.join(res_dir, f"cert_{name}_{bound}.txt")
    with open(cf, "w") as f:
        f.write(f"# polyhex window-grammar supersolution; spec {name}.spec (cells indexed in listed order, bit i = cell i)\n")
        f.write(f"# lines: S X o num  (hex masks: entry state, exit region (0 = root), exit state); y = num / 2^K\n")
        f.write(f"# claim: y_v >= x0 * F_v(y) for every Y-variable of the grammar closure  =>  lambda_hex <= {bound}\n")
        f.write(f"x0 {x0.numerator}/{x0.denominator}\nK {K}\nNY {C.NY}\n")
        for v in range(C.NY):
            f.write(f"{int(S[v]):x} {int(xl[xi[v]]):x} {int(o[v]):x} {num[v]}\n")
    h = hashlib.sha256(open(cf, "rb").read()).hexdigest()
    hs = hashlib.sha256(open(sp, "rb").read()).hexdigest()
    print(f"wrote {os.path.relpath(cf)} sha256 {h}; spec sha256 {hs}  ({time.time()-t0:.0f}s)", flush=True)
    here = os.path.dirname(os.path.abspath(__file__))
    t1 = time.time()
    r = subprocess.run([os.path.join(here, "wgram"), sp, cf], capture_output=True, text=True,
                       env=dict(os.environ, OMP_NUM_THREADS="1"))
    print(r.stdout.strip()); print(f"checker exit {r.returncode}, {time.time()-t1:.1f}s; total {time.time()-t0:.0f}s")
    import resource
    print(f"max RSS: driver {resource.getrusage(resource.RUSAGE_SELF).ru_maxrss/1e6:.2f} GB, checker {resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss/1e6:.2f} GB")

if __name__ == "__main__":
    main()
