import sys, time, pickle
from fractions import Fraction as Fr
from expand import expansion, polymul_check
k = 12; J = 6; delta = 3000
t = time.time()
E = expansion(k, J + 1)
print(f"k={k} states={E['n']} maxdepth={E['maxdepth']} star={E['states'][E['star']]} used_edges={len(E['r'])} umax={max(E['u'])}", flush=True)
print("m:", E['ms'], " build+expand", round(time.time()-t,1), "s", flush=True)
pickle.dump({kk: E[kk] for kk in ('ms','xs','star','n','f','u','r','c')}, open('/tmp/claude-0/-home-user-math-lab/57028dd2-d24f-55a7-b89b-7cf894a4973e/scratchpad/k12.pkl','wb'))
for d in (32, 31, 30):
    mx, mnx, P = polymul_check(E, J, delta, Fr(1, 2*d))
    print(f"d={d}: crude max bound {float(mx):.6g} (<=0 needed), min lower x {float(mnx):.6g}", flush=True)
mx = max(max(abs(v) for v in xj) for xj in E['xs'])
print("max |x_j| entry", mx, "time", round(time.time()-t,1))
