#!/usr/bin/env python3
"""Mid-size consistency checks (no brute force possible):
 (1) symmetry:      <u, T v> == <T u, v>   exactly, random u, v   (T = T^t)
 (2) complement:    (T v~)(~b) == (T v)(b)  exactly, v~(a) = v(~a)   (T(~a,~b) = T(a,b))
 (3) plan independence: two different edge orders + split choices give identical TV
 (4) sector 0:      (T v)(0) / v(0) = T(0,0) = number of Eulerian orientations of G (same for all v)
usage: test_mid.py a b c d e f
"""
import os, sys, subprocess, random
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
L = tuple(map(int, sys.argv[1:7])); n = L[0]*L[2]*L[5]; N = 1 << n
wd = f"/tmp/progB_mid_{'_'.join(map(str, L))}"; os.makedirs(wd, exist_ok=True)

def plan(tag, seed, split=None):
    p = f"{wd}/plan_{tag}.txt"
    cmd = [sys.executable, f"{HERE}/plan.py", "3", *map(str, L), "--out", p, "--seed", str(seed), "--iters", "5000"]
    if split: cmd += ["--split", *map(str, split)]
    print(subprocess.run(cmd, capture_output=True, text=True, check=True).stdout.strip())
    return p

def TV(p, v, tag):
    vf = f"{wd}/{tag}.u64"; v.tofile(vf)
    subprocess.run([f"{HERE}/progB", p, vf, f"{wd}/{tag}.raw", "--dump", f"{wd}/{tag}.dump"], check=True, capture_output=True)
    W = np.fromfile(f"{wd}/{tag}.dump", dtype=np.uint64).reshape(N, 3)
    return [int(w[0]) | (int(w[1]) << 64) | (int(w[2]) << 128) for w in W]

rng = np.random.default_rng(2026)
u = rng.integers(1, 2**40, size=N, dtype=np.uint64)
v = rng.integers(1, 2**63, size=N, dtype=np.uint64)
p1 = plan("a", 1); p2 = plan("b", 99, split=(2, 2))
Tv = TV(p1, v, "Tv"); Tu = TV(p1, u, "Tu")
ul = [int(x) for x in u]; vl = [int(x) for x in v]
lhs = sum(a*b for a, b in zip(ul, Tv)); rhs = sum(a*b for a, b in zip(Tu, vl))
print("symmetry <u,Tv>==<Tu,v>:", lhs == rhs)
vc = v[::-1].copy()                       # v~(a) = v(~a), index of ~a = N-1-a
Tvc = TV(p1, vc, "Tvc")
print("complement (Tv~)(~b)==(Tv)(b):", all(Tvc[N-1-b] == Tv[b] for b in range(N)))
Tv2 = TV(p2, v, "Tv2")
print("plan independence (other order, 2+2 split bits):", Tv2 == Tv)
print("T(0,0) =", Tv[0] // vl[0], "exact:", Tv[0] % vl[0] == 0, " via u:", Tu[0] // ul[0], Tu[0] % ul[0] == 0)
