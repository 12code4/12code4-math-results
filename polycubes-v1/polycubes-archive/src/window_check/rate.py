import sys, time
from grammar import build, growth
for d in map(int, sys.argv[1:]):
    S = build(d)
    t = time.time()
    lo, hi, U = growth(S)
    print(f"d={d}: x_c in [{lo:.12f}, {hi:.12f}]  growth 1/x_c ~ {1/hi:.8f} .. {1/lo:.8f}  ({time.time()-t:.1f}s)", flush=True)
