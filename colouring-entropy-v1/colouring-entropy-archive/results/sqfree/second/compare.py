"""Compare my certified enclosures with the other program's (hex CW bounds); both must contain lambda."""
import re, glob
from decimal import Decimal as Dm
mine = {}
for line in open("results.txt"):
    m = re.match(r"q=(\d+) k=(\d+) lo=(\S+) hi=(\S+)", line)
    if m: mine[int(m[1]), int(m[2])] = (float(m[3]), float(m[4]))
import os; d = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..") + "/"
for f in sorted(glob.glob(d + "q*.txt")):
    q = k = None
    for line in open(f):
        m = re.match(r"q=(\d+) k=(\d+)", line)
        if m: q, k = int(m[1]), int(m[2])
        m = re.match(r"CW lo=(\S+) hi=(\S+)", line)
        if m:
            lo, hi = float.fromhex(m[1]), float.fromhex(m[2])
            a, b = mine[q, k]
            ov = max(a, lo) <= min(b, hi)
            inside = a <= lo and hi <= b
            print(f"q={q} k={k:2d} theirs [{Dm(lo)}, {Dm(hi)}]  mine [{Dm(a)}, {Dm(b)}]  overlap={ov} theirs_inside_mine={inside}")
