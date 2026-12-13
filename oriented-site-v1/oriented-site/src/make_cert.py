"""Find a potential at p = a/2^16 with the float solver and certify it with integer arithmetic.
Usage: make_cert.py k a    -> writes ../results/cert_k{k}_a{a}.npz (H int32, scale 2^20) and prints the check."""
import sys, time, hashlib, numpy as np
from edge_chain import solve, certify
k = int(sys.argv[1]); a = int(sys.argv[2]); m = 16; SB = 20
p = a / 2**m
t = time.time()
h, gmin, gmax, it = solve(k, p, iters=6000, tol=1e-12)
print(f"k={k} p={a}/2^{m}={p:.8f} float gain in [{gmin:.4e},{gmax:.4e}] iters={it} {time.time()-t:.0f}s", flush=True)
h = h - h.mean()
D, H = certify(h, k, a, m, scale_bits=SB)
H32 = H.astype(np.int32); assert (H32 == H).all()
print(f"certified max_s (T h - h) <= {D} * 2^-{SB} = {D/2**SB:.4e}  -> {'PASS' if D < 0 else 'FAIL'}", flush=True)
fn = f"../results/cert_k{k}_a{a}.npz"
np.savez_compressed(fn, H=H32, k=k, a=a, m=m, scale_bits=SB)
print(fn, hashlib.sha256(open(fn,'rb').read()).hexdigest(), f"{time.time()-t:.0f}s")
