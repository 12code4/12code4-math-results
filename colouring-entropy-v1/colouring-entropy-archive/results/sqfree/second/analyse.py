"""Outward-rounded ratio bounds from results.txt (certified double enclosures)."""
import re
from decimal import Decimal as Dm, getcontext, ROUND_FLOOR, ROUND_CEILING
getcontext().prec = 60
E = Dm(10) ** -12

lam = {}
for line in open("results.txt"):
    m = re.match(r"q=(\d+) k=(\d+) lo=(\S+) hi=(\S+)", line)
    if m:
        q, k = int(m[1]), int(m[2])
        lam[q, k] = (Dm(float(m[3])), Dm(float(m[4])))   # exact double values

fl = lambda x: x.quantize(E, rounding=ROUND_FLOOR)
ce = lambda x: x.quantize(E, rounding=ROUND_CEILING)

print("Certified enclosures (outward to 12 decimals):")
for (q, k), (lo, hi) in sorted(lam.items()):
    print(f"  q={q} k={k:2d}  [{fl(lo)}, {ce(hi)}]")

print("\nLower bounds lambda_{k+1}/lambda_k (lo_{k+1}/hi_k, floored) and upper ends (hi/lo, ceiled):")
for q in sorted({q for q, _ in lam}):
    for k in sorted(k for qq, k in lam if qq == q):
        if (q, k + 1) in lam:
            L = lam[q, k + 1][0] / lam[q, k][1]; U = lam[q, k + 1][1] / lam[q, k][0]
            print(f"  q={q} k={k:2d} {'odd ' if k % 2 else 'even'}  ratio in [{fl(L)}, {ce(U)}]")

lo3, hi3 = lam[6, 3]; lo5, hi5 = lam[6, 5]
print("\nChang-Shrock q=6: (lam5/lam3)^(1/2) >=", fl((lo5 / hi3).sqrt()), " (upper end", ce((hi5 / lo3).sqrt()), ")")
q = Dm(6)
cf = ((q - 2) * (q * q - 3 * q + 5) + ((q * q - 5 * q + 7) * (q ** 4 - 5 * q ** 3 + 11 * q * q - 12 * q + 8)).sqrt()) / 2
print("closed form lambda_3(q=6) =", cf, " inside enclosure:", lo3 <= cf <= hi3)

W3 = (Dm(4) / 3) ** Dm("1.5")
print("\nq=3: W =", W3)
ks = sorted(k for qq, k in lam if qq == 3)
for k in ks:
    if (3, k + 1) in lam:
        U = lam[3, k + 1][1] / lam[3, k][0]; L = lam[3, k + 1][0] / lam[3, k][1]
        print(f"  k={k:2d} {'odd ' if k % 2 else 'even'} ratio in [{fl(L)}, {ce(U)}]  W - upper = {W3 - U:.3e}")
