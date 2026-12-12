"""Compare two bridges_per certificate outputs (Claude, machine 3): CERT lines must agree exactly; LOW lines
may differ in summation order (lean vs exact top span): report the largest relative difference.
Usage: python3 compare_low.py A B"""
import sys
def rd(fn):
    c, l, x = {}, {}, None
    for line in open(fn, errors='replace'):
        t = line.split()
        if not t: continue
        if t[0] == 'XC': x = t[1]
        elif t[0] == 'CERT': c[tuple(t[1:4])] = tuple(t[4:8])
        elif t[0] == 'LOW': l[tuple(t[1:4])] = float.fromhex(t[4])
    return x, c, l
xa, ca, la = rd(sys.argv[1]); xb, cb, lb = rd(sys.argv[2])
print('XC equal:', xa == xb)
common = set(ca) & set(cb)
print(f'CERT: {len(ca)} vs {len(cb)} lines, {len(common)} common, {sum(ca[k] != cb[k] for k in common)} differ')
cl = set(la) & set(lb)
print(f'LOW: {len(la)} vs {len(lb)} lines, {len(cl)} common, max rel diff {max((abs(la[k]-lb[k])/lb[k] for k in cl), default=0):.3e}')
