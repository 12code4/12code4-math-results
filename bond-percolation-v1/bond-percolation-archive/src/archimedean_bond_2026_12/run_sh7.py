import sys
from region import *
from front import get_pattern
from rsearch import opt
pat = get_pattern("sh")
blob = [(0,0),(1,0),(2,0),(0,1),(1,1),(0,2),(-1,1)]
L = ((2,1),(-1,3))
kind = sys.argv[1]
for o in range(7):
    R = Region(blob, L, pat, ox=o, oy=0)
    if kind == "lower": r = opt(R, kind, 0.35, 0.35, 0.03, 0.25, 0.5, rounds=2, log=lambda s: None)
    else: r = opt(R, kind, 0.5, 0.5, 0.03, 0.35, 0.75, rounds=2, log=lambda s: None)
    print(o, float(r[0]), float(r[1]), r[2], flush=True)
