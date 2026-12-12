"""Cross-check: exact supersolution check of the LEAD's recursion at a given x (default 1/9.2620),
U from the lead's own float fixed-point iteration.  Usage (from src/window): python3 ../referee_window/lead_at.py 9.2620"""
import sys, time, math
sys.path.insert(0, '.')
from flint import fmpq
from dag import build, arrays, iterate
from cert import exact_check
inv = sys.argv[1] if len(sys.argv) > 1 else '9.2620'
num = int(round(float(inv)*10**5))
x = fmpq(10**5, num)
t0 = time.time()
B = build(3)
layers, pr = arrays(B); NP = len(B['plist']); ND = len(B['dplist'])
xf = float(x)
for xp_fac in (1 + 2e-6, 1 + 1e-6, 1 + 3e-6):
    T, it = iterate(xf*xp_fac, layers, pr, NP, ND, itmax=400000, tol=1e-15)
    print(f"x'={xf*xp_fac:.12f}: iterations {it}, converged={T is not None and it < 400000}", flush=True)
    if T is None: continue
    U = [fmpq(math.ceil(t*(1+1e-11)*10**15), 10**15) for t in T]
    ok, worst, nfail = exact_check(B, x, U)
    print(f"exact check of lead recursion at x = {x} (1/x = {float(1/x):.6f}): ok={ok} worst={worst:.12f} fails={nfail}  {time.time()-t0:.0f}s", flush=True)
    if ok: break
