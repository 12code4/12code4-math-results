import sys
sys.path.insert(0,'.')
from hd_lower_loops import loop_poly, peval, CLASSES
N=int(sys.argv[1]); ds=[int(x) for x in sys.argv[2:]]
for n in range(4,N+1,2):
    p=loop_poly(n,0,[],None)
    for d in ds: print('L',n,d,peval(p,d))
    for c,(a,A,e) in CLASSES.items():
        p=loop_poly(n,a,A,e)
        for d in ds:
            if d>=a: print(c,n,d,peval(p,d))
