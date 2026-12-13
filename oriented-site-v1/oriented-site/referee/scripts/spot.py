"""Referee spot check of real certificates: T h(s) - h(s) for selected states, computed by the
geometric definition (explicit occupied set, explicit sum over J to JMAX, explicit law of s').
Float64; only selected states (not a rerun of the full certificate check)."""
import sys, random
import numpy as np

JMAX = 400


def Dstate(h, k, p, s, cache):
    C = {0} | {-2 * i for i in range(1, k) if (s >> (i - 1)) & 1} | {-2 * i for i in range(k, JMAX + 3 * k)}
    q = [p if ((1 - 2 * j - 1) in C or (1 - 2 * j + 1) in C) else 0.0 for j in range(JMAX + k + 2)]
    n = k - 1
    tot = 0.0; surv = 1.0
    for j in range(JMAX):
        pj = surv * q[j]
        if pj > 0:
            key = tuple(q[j + 1:j + k])
            if key not in cache:
                w = np.ones(1)
                for i in range(n, 0, -1):
                    w = np.kron(w, np.array([1 - q[j + i], q[j + i]]))
                cache[key] = float(w @ h)
            tot += pj * (1 - 2 * j + cache[key])
        surv *= 1 - q[j]
    return tot - h[s]


if __name__ == '__main__':
    path = sys.argv[1]
    states = [int(x) for x in sys.argv[2].split(',')] if len(sys.argv) > 2 and sys.argv[2] else []
    d = np.load(path)
    k = int(d['k']); a = int(d['a']); sc = int(d['scale_bits'])
    H = d['H']; h = H.astype(np.float64) / 2 ** sc
    p = a / 2 ** int(d['m'])
    random.seed(7)
    extra = [0, (1 << (k - 1)) - 1] + [random.randrange(1 << (k - 1)) for _ in range(6)]
    cache = {}
    print(f'k={k} a={a} p={p} |H|max={np.abs(H).max()} (2^{np.log2(np.abs(H).max()):.1f})')
    for s in states + extra:
        print(f'  s={s:8d}  Th-h = {Dstate(h, k, p, s, cache):.10e}')
