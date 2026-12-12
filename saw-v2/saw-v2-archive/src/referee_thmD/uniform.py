import sys, time
from fractions import Fraction as Fr
from expand import expansion, polymul_check, threshold
k = int(sys.argv[1]); delta = int(sys.argv[2])
J = k // 2
t = time.time()
E = expansion(k, J + 1)
ms = E['ms']
print(f"k={k} states={E['n']} delta={delta}")
print("Lambda: q", " ".join(f"{m:+d}/q^{j-1}" for j, m in enumerate(ms[1:J+2], 1)), f"[last +delta -> {ms[J+1]+delta}]")
d0 = threshold(E, J, delta, dmin=k//2, dmax=int(sys.argv[3]) if len(sys.argv) > 3 else 10**4)
print("crude uniform threshold d0 =", d0)
if d0:
    mx, mnx, _ = polymul_check(E, J, delta, Fr(1, 2*d0))
    print(" at d0: max bound", float(mx), " min lower x", float(mnx))
print("time", round(time.time()-t,1))
