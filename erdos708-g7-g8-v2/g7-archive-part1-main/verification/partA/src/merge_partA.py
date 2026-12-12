#!/usr/bin/env python3
"""merge_partA.py -- merge pass 1 (600 s per-line limit) and pass 2 (no limit) of the
Part A K-line re-decide for 99 <= M <= 124, and compare with the original run.

The original run (g7f_window2, lab commit a091453) decided every K line of the
certificate OK (a K line is only emitted as a proved bound), so "agree" means our
independent checker refg7m_exact_m2_claude also says OK on the same (M0, T, p^e) data.

Checks: every id in results/list/used_ids.txt.gz is decided in pass 1 exactly once;
every pass-1 CAP is decided in pass 2 exactly once; pass 2 holds nothing else;
each output line names the same M0, T and exponent list as the certificate.
Prints a per-M0 table and the final counts. Python stdlib only.
"""
import glob, gzip, re, sys
from collections import Counter, defaultdict

cert = {}
with gzip.open("results/list/todo.cert.txt.gz", "rt") as f:
    for ln in f:
        if ln.startswith("K "):
            t = ln.split(); cert[t[1]] = (int(t[2]), int(t[3]), " ".join(t[4:]))
with gzip.open("results/list/used_ids.txt.gz", "rt") as f:
    usedrows = [ln.split() for ln in f if ln.strip() and not ln.startswith("#")]
used = [r[0] for r in usedrows]
assert set(used) <= set(cert), "used id missing from certificate"
for r in usedrows:  # the id list repeats M0, T and the core; they must match the certificate
    core = r[4:r.index(";")]
    if (int(r[2]), int(r[3]), " ".join(core)) != cert[r[0]]:
        sys.exit(f"id list disagrees with certificate on {r[0]}")
assert len(used) == len(set(used)), "duplicate used ids"

def load(pattern):
    res = {}
    for p in sorted(glob.glob(pattern)):
        for ln in open(p):
            t = ln.split()
            if len(t) < 2 or t[1] not in ("OK", "FAIL", "CAP"):
                continue
            kid = t[0]
            if kid in res: sys.exit(f"{kid} decided twice ({p})")
            m0, T, pe = cert[kid]
            if not ln.split(" ", 2)[2].startswith(f"M {m0} T {T} "):
                sys.exit(f"{kid}: M/T mismatch in {p}")
            exps = re.findall(r"(\d+)\^(\d+)", ln)
            if exps and " ".join(a for pq in exps for a in pq) != pe:
                sys.exit(f"{kid}: exponent list mismatch in {p}")
            m = re.search(r"nodes (\d+) time ([\d.]+)", ln)
            res[kid] = (t[1], int(m.group(1)) if m else None, float(m.group(2)) if m else None)
    return res

p1 = load("results/pass1/shard*.part*.txt")
p2 = load("results/pass2/g*.part*.txt")
assert set(p1) == set(used), f"pass 1 covers {len(p1)} of {len(used)}"
caps = {k for k, v in p1.items() if v[0] == "CAP"}
assert set(p2) == caps, "pass 2 set differs from pass-1 CAPs"
final = {k: (p2[k] if k in caps else p1[k]) for k in used}

by = defaultdict(Counter)
for k, (v, _, _) in final.items():
    by[cert[k][0]][v] += 1
print("M0  lines  OK  FAIL  CAP")
for m0 in sorted(by):
    c = by[m0]; print(f"{m0:3d} {sum(c.values()):6d} {c['OK']:6d} {c['FAIL']:4d} {c['CAP']:4d}")
tot = Counter(v for v, _, _ in final.values())
print(f"TOTAL {len(final)} lines: OK {tot['OK']} FAIL {tot['FAIL']} CAP {tot['CAP']}")
p1c = Counter(v for v, _, _ in p1.values())
print(f"pass 1: OK {p1c['OK']} FAIL {p1c['FAIL']} CAP {p1c['CAP']}; pass 2 (the {len(caps)} CAPs): "
      + " ".join(f"{k} {v}" for k, v in sorted(Counter(v for v, _, _ in p2.values()).items())))
t1 = sum(x[2] for x in p1.values() if x[2] is not None)
t2 = sum(x[2] for x in p2.values())
print(f"checker CPU-time sum: pass 1 {t1/3600:.2f} h (decided lines), pass 2 {t2/3600:.2f} h")
print("pass-2 lines:")
for k in sorted(p2, key=lambda k: (cert[k][0], k)):
    v, n, s = p2[k]; print(f"  {k} M0 {cert[k][0]} T {cert[k][1]}: {v} nodes {n} time {s:.0f} s")
print("lines that timed out on machine 2 (original recheck):")
for k in ["2003887", "1017193", "1017281", "2010610", "6004665", "6004805", "6005552", "6005717"]:
    v, n, s = final[k]; print(f"  {k} M0 {cert[k][0]}: {v} nodes {n} time {s:.0f} s ({'pass 2' if k in caps else 'pass 1'})")
ok = tot["FAIL"] == 0 and tot["CAP"] == 0
print("VERDICT:", "ALL AGREE" if ok else "NOT ALL AGREE")
sys.exit(0 if ok else 1)
