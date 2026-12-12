"""Float search driver for (3,4,6,4) (oracle: claude_indep_check).  (Claude, 2026-12-07)"""
import subprocess, os, tempfile, math
from f3464 import lat_law, ref_law, crit
from l3464 import unit_terminals
CIC = "/tmp/cic"

def fixsum(L):
    """exact Fractions of the float values, largest entry adjusted so the law sums to 1"""
    from fractions import Fraction
    L = {k: Fraction(v) for k, v in L.items() if v > 0}
    m = max(L, key=L.get); L[m] = 1 - sum(v for k, v in L.items() if k != m)
    return L

def d40(x):
    from front import dec
    return dec(x)

def write(R, path, p, prm, kind):
    P = fixsum(lat_law(p)); Q = fixsum(ref_law(*prm))
    keys = sorted(set(P) | set(Q))
    with open(path, "w") as f:
        f.write(f"KIND {kind}\nK 58\nB {len(R.boundary)} " + " ".join(str(R.vid[v]) for v in R.boundary) + "\n")
        f.write(f"U {len(R.zs)}\n")
        for z in R.zs:
            f.write("T 6 " + " ".join(str(R.vid[v]) for v in unit_terminals(z)) + f"\nL {len(keys)}\n")
            for k in keys:
                f.write(" ".join(map(str, k)) + f" {d40(P.get(k, 0))} {d40(Q.get(k, 0))}\n")

def check(R, p, prm, kind):
    fd, path = tempfile.mkstemp(prefix="s34", suffix=".txt", dir="/tmp/w"); os.close(fd)
    write(R, path, p, prm, kind)
    out = subprocess.run([CIC, path], capture_output=True, text=True)
    os.unlink(path)
    if "RESULT" not in out.stdout: raise RuntimeError(out.stdout[-300:] + out.stderr[-300:])
    return "RESULT: VERIFIED" in out.stdout

def solve(x, idx, kind, eps=1e-9):
    def c(v):
        q = list(x); q[idx] = v; return crit(*q)
    lo, hi = 0.0, 1.0
    if c(lo) > 0 or c(hi) < 0: return None
    for _ in range(50):
        m = (lo + hi) / 2
        if c(m) < 0: lo = m
        else: hi = m
    q = list(x); q[idx] = max(0.0, lo - eps) if kind == "lower" else min(1.0, hi + eps)
    return tuple(q)

def best_p(R, prm, kind, lo, hi, tol=2e-7):
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if (kind == "lower") == check(R, mid, prm, kind): lo = mid
        else: hi = mid
    return lo if kind == "lower" else hi

def opt(R, kind, x0, idx, step0, lo, hi, rounds=4, log=print, fixed=()):
    better = (lambda a, b: a > b) if kind == "lower" else (lambda a, b: a < b)
    free = [k for k in range(4) if k != idx and k not in fixed]
    def ev(x):
        prm = solve(x, idx, kind)
        if prm is None: return None, None
        return best_p(R, prm, kind, lo, hi), prm
    x = list(x0); best, prm = ev(x); step = step0
    if best is None: raise ValueError("start not solvable")
    for rd in range(rounds):
        moved = True
        while moved:
            moved = False
            for k in free:
                for d in (step, -step):
                    nx = list(x); nx[k] += d
                    if not (0 <= nx[k] <= 1): continue
                    v, pr = ev(nx)
                    if v is not None and better(v, best):
                        x, best, prm, moved = nx, v, pr, True
        step /= 3
        log(f"  [{kind}] round {rd}: p={best:.7f} prm={[round(q, 6) for q in prm]}", flush=True)
    return best, prm
