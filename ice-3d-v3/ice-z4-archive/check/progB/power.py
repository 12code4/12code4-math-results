#!/usr/bin/env python3
"""Validation (c): exact-integer power iteration with progB on a section.
Each step: X = T V exactly (progB --dump), upper bound max_b X(b)/V(b) >= rho(T)
(Collatz-Wielandt, V > 0), lower bound min_{b in sector p} X(b)/V(b) <= rho(T_p) <= rho(T).
Then V <- max(1, ceil(X / 2^s)) with s chosen to keep entries below 2^52.

usage: power.py dim a b c [d e f] --iters K
"""
import os, sys, subprocess, argparse
import numpy as np
from fractions import Fraction
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import finalize

ap = argparse.ArgumentParser()
ap.add_argument("dim", type=int); ap.add_argument("L", type=int, nargs="+")
ap.add_argument("--iters", type=int, default=60)
a = ap.parse_args()
wd = "/tmp/progB_power"; os.makedirs(wd, exist_ok=True)
plan = f"{wd}/plan.txt"
subprocess.run([sys.executable, f"{HERE}/plan.py", str(a.dim), *map(str, a.L), "--out", plan, "--iters", "2000"], check=True)
n = int(open(plan).read().split()[a.dim*3 if a.dim == 3 else 4]) if False else None
with open(plan) as F:
    F.readline(); F.readline(); n = int(F.readline().split()[0])
N = 1 << n
pop = np.array([bin(i).count("1") for i in range(N)])
V = np.ones(N, dtype=np.uint64)
for it in range(a.iters):
    vf = f"{wd}/V.u64"; V.tofile(vf)
    subprocess.run([f"{HERE}/progB", plan, vf, f"{wd}/raw.txt", "--dump", f"{wd}/dump.bin"], check=True, capture_output=True)
    W = np.fromfile(f"{wd}/dump.bin", dtype=np.uint64).reshape(N, 3)
    X = [int(w[0]) + (int(w[1]) << 64) + (int(w[2]) << 128) for w in W]
    Vl = [int(v) for v in V]
    D = finalize.parse_raw(f"{wd}/raw.txt")
    up = max(Fraction(s["X"], s["V"]) for s in D["sectors"].values())
    psec = max(D["sectors"], key=lambda p: Fraction(D["sectors"][p]["X"], D["sectors"][p]["V"]))
    low = min(Fraction(X[b], Vl[b]) for b in range(N) if pop[b] == psec)
    print(f"iter {it}: sector {psec}  upper^(1/n) <= {finalize.root_up(up, n, 12)}  "
          f"lower^(1/n) ~ {float(low)**(1.0/n):.12f}", flush=True)
    if finalize.root_up(up, n, 10) == finalize.root_up(low, n, 10) and it > 3:
        print(f"converged: rho(T)^(1/{n}) rounded up to 10 decimals = {finalize.root_up(up, n, 10)}")
        break
    mx = max(X); s = max(0, mx.bit_length() - 52)
    V = np.array([max(1, -((-x) >> s)) for x in X], dtype=np.uint64)
