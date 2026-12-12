import sys, warnings, json, time, hashlib
warnings.filterwarnings("ignore")
from gmpy2 import mpq
import dfs_state as G, mpsolve, certify
R = int(sys.argv[1]); B = mpq(sys.argv[2])   # claimed bound
t0 = time.time()
tlist, types, outs = G.build(R, verbose=False)
var, rules = G.equations(tlist, types, outs)
maxk = max(len(x) for rr in rules for x in rr)
S = mpsolve.System(rules, maxk=maxk)
lo, hi, _ = S.critical()
print(f"R={R} vars={len(var)} critical growth ~ {1/lo:.10f}")
x0 = 1 / B
assert float(x0) < lo, "claimed bound below numerical critical value"
x1 = (float(x0) + lo) / 2
y = certify.make_certificate(rules, x0, x1, S)
ok, info = certify.verify(rules, x0, y)
print(f"claimed bound {B} = {float(B)}: certificate {'VALID' if ok else 'FAILED at var %s' % info}; max ratio x0F(y)/y = {float(info) if ok else None}; time {time.time()-t0:.0f}s")
if ok:
    out = {"R": R, "bound": str(B), "x0": str(x0), "nvars": len(var),
           "rules": rules, "y": [str(v) for v in y]}
    fn = f"../results/cert_dfs_R{R}_{str(B).replace('/','_')}.json"
    s = json.dumps(out)
    open(fn, "w").write(s)
    print("wrote", fn, "sha256", hashlib.sha256(s.encode()).hexdigest())
