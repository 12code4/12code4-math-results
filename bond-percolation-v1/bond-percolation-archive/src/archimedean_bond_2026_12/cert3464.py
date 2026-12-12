"""Exact certificate for a (3,4,6,4) bond bound with a general side law (Claude, 2026-12-07).
Usage: python3 cert3464.py REGION KIND p qaa q1 q2 OUTPREFIX
  q_aa, q_1, q_2 exact decimals; q_all is set exactly (bisection on the exact crit to 10^-12,
  rounded to the safe side), q_sep = 1 - the rest.  Writes OUTPREFIX.in (checker input with the
  EXACT unit laws as 40-digit decimals rounded down) and OUTPREFIX.q (the exact side law),
  then runs claude_indep_check on it."""
import sys, os, subprocess, math, time
from fractions import Fraction as F
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from l3464 import lat_unit_law, unit_terminals
from g3464 import crit_q_exact, ref_unit_law_q
from r3464 import Region3464
from front import dec
from x3464_exact import REGIONS

def exact_q(qaa, q1, q2, kind, den=10**12):
    rest = 1 - qaa - q1 - q2
    c = lambda a: crit_q_exact([rest - a, qaa, q1, q2, a])
    lo, hi = F(0), rest
    assert c(lo) < 0 < c(hi)
    for _ in range(44):
        m = (lo + hi) / 2
        if c(m) < 0: lo = m
        else: hi = m
    a = F(math.floor(lo * den), den) if kind == "lower" else F(math.ceil(hi * den), den)
    q = [rest - a, qaa, q1, q2, a]
    cr = c(a)
    assert min(q) >= 0 and sum(q) == 1 and ((cr < 0) if kind == "lower" else (cr > 0))
    return q, cr

def main():
    reg, kind, p = sys.argv[1], sys.argv[2], F(sys.argv[3])
    qaa, q1, q2 = (F(v) for v in sys.argv[4:7]); out = sys.argv[7]
    q, cr = exact_q(qaa, q1, q2, kind)
    R = Region3464(*REGIONS[reg])
    with open(out + ".q", "w") as f:
        f.write(f"# (3,4,6,4) bond, region {reg}, {kind}, p = {p}\n# side law on (a1,a2,Z): q_sep q_aa q_1 q_2 q_all (exact)\n")
        for v in q: f.write(f"{v.numerator}/{v.denominator}\n")
        f.write(f"# generator crit = {float(cr):.6e}\n")
    with open(out + ".in", "w") as f:
        f.write(f"# (3,4,6,4) bond {kind} bound, region {reg}, p = {p}; exact laws, 40-digit decimals rounded down\n")
        f.write(f"KIND {kind}\nK 58\nB {len(R.boundary)} " + " ".join(str(R.vid[v]) for v in R.boundary) + f"\nU {len(R.zs)}\n")
        for z in R.zs:
            P, Q = lat_unit_law(z, p), ref_unit_law_q(z, q)
            assert sum(P.values()) == 1 and sum(Q.values()) == 1
            keys = sorted(set(P) | set(Q))
            f.write("T 6 " + " ".join(str(R.vid[v]) for v in unit_terminals(z)) + f"\nL {len(keys)}\n")
            for k in keys: f.write(" ".join(map(str, k)) + f" {dec(P.get(k, 0))} {dec(Q.get(k, 0))}\n")
    print("side law:", [str(v) for v in q], "crit", float(cr))
    print("q-string: q:" + ",".join(str(v) for v in q))
    r = subprocess.run(["/tmp/cic", out + ".in"], capture_output=True, text=True)
    print(r.stdout[-600:])

if __name__ == "__main__":
    main()
