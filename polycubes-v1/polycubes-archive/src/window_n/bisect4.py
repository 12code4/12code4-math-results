import pickle, gzip, sys, time, numpy as np
sys.path.insert(0, '.')
import newton
S = pickle.load(gzip.open('/tmp/d4N.pkl.gz'))
lo, hi = 13.0, 14.6   # growth: lo infeasible(no FP), hi feasible
U = newton.fixed_point(S, 1/hi, plain=300, verbose=False); assert U is not None
best = (hi, U)
while hi - lo > 2e-6:
    g = (lo + hi) / 2; t = time.time()
    Ug = newton.fixed_point(S, 1/g, U0=best[1], plain=0, newton=25)
    ok = Ug is not None
    print(f'g={g:.7f} fp={ok} {time.time()-t:.0f}s', flush=True)
    if ok: hi = g; best = (g, Ug)
    else: lo = g
print('growth in', lo, hi, flush=True)
np.save('/tmp/d4N_U.npy', best[1]); print('saved U at', best[0])
