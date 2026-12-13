import sys
from rowlp_own import check_b
from common import factor
for M in [int(a) for a in sys.argv[1:]]:
    worst=(-1,None); bad=[]
    for b in range(2, M+1):
        w = check_b(M, b, factor(b))
        if w is None or w > 2+1e-7: bad.append((b,w))
        if w is not None and w > worst[0]: worst=(w,b)
    print(f"M={M}: LP on ALL rows b in [2,M] (no F1/F2 shortcut): largest optimum {worst}, rows above 2: {bad[:8]}")
