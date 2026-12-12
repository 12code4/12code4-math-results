"""Size statistics of the N1 type system: types, keys, entries, and the size of an
undeduplicated DP (sum over types T, positions i, cousin bit b of 2^{|A_i|})."""
import sys, time
from n1gram import N1, Structure
for d in map(int, sys.argv[1:]):
    t0 = time.time()
    St = Structure(N1(d))
    trans = 0; slots = 0
    for t, (K, A) in enumerate(St.order):
        for i in range(int(St.m[t])):
            nb = 1 + (St.k1[t, i] >= 0)
            slots += nb
            trans += nb * 2 ** bin(A[i]).count('1')
    print(f"d={d}: types={St.nt} (leaf incl.), max children={St.maxm}, keys={St.nkeys}, key entries={St.E}, "
          f"W1 pairs={len(St.need)}; undeduplicated DP: {slots} (T,i,b) slots, {trans} transitions ({time.time()-t0:.1f}s)", flush=True)
