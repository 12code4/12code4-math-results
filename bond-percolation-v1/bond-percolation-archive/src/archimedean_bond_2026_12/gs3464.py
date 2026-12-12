"""Search driver for general side laws (float; oracle claude_indep_check).  (Claude, 2026-12-07)"""
import subprocess, os, tempfile, random, time
from f3464 import lat_law
from g3464 import ref_law_q, crit_q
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

def write(R, path, p, Q, kind):
    P = fixsum(lat_law(p)); Q = fixsum(Q); keys = sorted(set(P) | set(Q))
    with open(path, "w") as f:
        f.write(f"KIND {kind}\nK 58\nB {len(R.boundary)} " + " ".join(str(R.vid[v]) for v in R.boundary) + f"\nU {len(R.zs)}\n")
        for z in R.zs:
            f.write("T 6 " + " ".join(str(R.vid[v]) for v in unit_terminals(z)) + f"\nL {len(keys)}\n")
            for k in keys: f.write(" ".join(map(str, k)) + f" {d40(P.get(k, 0))} {d40(Q.get(k, 0))}\n")

def check(R, p, Q, kind):
    fd, path = tempfile.mkstemp(prefix="g34", suffix=".txt", dir="/tmp/w"); os.close(fd)
    write(R, path, p, Q, kind)
    out = subprocess.run([CIC, path], capture_output=True, text=True); os.unlink(path)
    if "RESULT" not in out.stdout: raise RuntimeError(out.stdout[-300:] + out.stderr[-300:])
    return "RESULT: VERIFIED" in out.stdout

def solve(x, kind, eps=1e-9):
    """x = (q_aa, q_1, q_2) fixed; choose q_all, q_sep = 1 - rest, just off criticality."""
    rest = 1 - sum(x)
    if rest < 0: return None
    c = lambda a: crit_q([rest - a, x[0], x[1], x[2], a])
    if c(0) > 0 or c(rest) < 0: return None
    lo, hi = 0.0, rest
    for _ in range(55):
        m = (lo + hi) / 2
        if c(m) < 0: lo = m
        else: hi = m
    a = max(0.0, lo - eps) if kind == "lower" else min(rest, hi + eps)
    q = [rest - a, x[0], x[1], x[2], a]
    if min(q) < 0: return None
    return q

def best_p(R, Q, kind, lo, hi, tol):
    while hi - lo > tol:
        m = (lo + hi) / 2
        if (kind == "lower") == check(R, m, Q, kind): lo = m
        else: hi = m
    return lo if kind == "lower" else hi
