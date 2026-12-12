import sys, fast_n, newton, numpy as np
d=int(sys.argv[1]); mode=sys.argv[2]; lo=float(sys.argv[3]); hi=float(sys.argv[4]); tol=float(sys.argv[5]) if len(sys.argv)>5 else 1e-6
S=fast_n.build(d,mode,verbose=True)
U=newton.fixed_point(S,1/hi,plain=400); assert U is not None
while hi-lo>tol:
    g=(lo+hi)/2; Ug=newton.fixed_point(S,1/g,U0=U,plain=0,newton=25)
    print(f'g={g:.7f} {Ug is not None}', flush=True)
    if Ug is not None: hi=g; U=Ug
    else: lo=g
print(d, mode, 'growth in', lo, hi, flush=True)
if len(sys.argv)>6: np.save(sys.argv[6], U); print('saved U at', hi)
