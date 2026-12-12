import sys, os, numpy as np
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'window_check'))
from fast_n import build
from analysis import fixed_point
def rate(S, lo, hi):
    U = fixed_point(S, lo, None, it_plain=3000, newton=40)
    assert U is not None
    while hi - lo > 1e-10:
        mid = (lo + hi) / 2
        Um = fixed_point(S, mid, U, it_plain=0, newton=15)
        if Um is not None: lo, U = mid, Um
        else: hi = mid
    return 1/hi, 1/lo
if __name__ == '__main__':
    d = int(sys.argv[1])
    for mode in sys.argv[2:]:
        S = build(d, mode, verbose=False)
        print(d, mode, len(S['types']), rate(S, 1/(4*d*d), 1/(2*d-1)))
