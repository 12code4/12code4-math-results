"""Series of the N1-grammar total GF from the type recursion (n1gram.Structure)."""
import sys, time, numpy as np
from n1gram import N1, Structure
d = int(sys.argv[1]); N = int(sys.argv[2])
t0 = time.time()
St = Structure(N1(d))
print(f"d={d}: types={St.nt} keys={St.nkeys} entries={St.E} pair-entries={St.npairent} ({time.time()-t0:.1f}s)", flush=True)
U = np.zeros((St.nt, N + 1), np.int64)
for h in range(N):
    Phi = St.phi_series(U, N)
    Un = np.zeros_like(U); Un[:, 1:] = Phi[:, :N]
    U = Un
tot = U[St.roots].sum(axis=0)
print(f"d={d} N1 series from types, n=1..{N}: {tot[1:].tolist()} ({time.time()-t0:.1f}s)", flush=True)
