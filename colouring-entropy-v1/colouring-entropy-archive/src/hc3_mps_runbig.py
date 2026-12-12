import sys, numpy as np
sys.path.insert(0, "src")
import hc3_mps_lower as m
for D in (24, 32):
    f, P = m.optimise(D, steps=3000, lr=0.03)
    print(f"D={D}: best W >= {np.exp(f/4):.12f}", flush=True)
    np.save(f"results/hc3/mps/P_D{D}.npy", P)
