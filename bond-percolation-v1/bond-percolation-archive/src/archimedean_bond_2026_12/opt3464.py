"""Coordinate search over (t,s,y,r) with one coordinate solved on the critical surface."""
import sys, time
from fractions import Fraction as F
from r3464 import Region3464, solve, best_p

def opt(R, kind, x0, idx, step0, lo, hi, rounds=3, log=print, fixed=()):
    better = (lambda a, b: a > b) if kind == "lower" else (lambda a, b: a < b)
    free = [k for k in range(4) if k != idx and k not in fixed]
    x = [F(v).limit_denominator(10**6) for v in x0]
    def evalx(x):
        prm = solve(tuple(x), idx, kind)
        if prm is None: return None, None
        return best_p(R, prm, kind, lo, hi)[0], prm
    best, prm = evalx(x)
    step = F(step0).limit_denominator(10**6)
    for rd in range(rounds):
        moved = True
        while moved:
            moved = False
            for k in free:
                for d in (step, -step):
                    nx = list(x); nx[k] += d
                    if not (0 <= nx[k] <= 1): continue
                    v, pr = evalx(nx)
                    if v is not None and better(v, best):
                        x, best, prm, moved = nx, v, pr, True
        step /= 3
        log(f"  [{kind}] round {rd}: p={best:.7f} prm={[round(float(q),6) for q in prm]}")
    return best, prm
