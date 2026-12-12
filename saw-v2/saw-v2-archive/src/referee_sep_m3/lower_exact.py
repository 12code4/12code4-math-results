"""Referee m3 (sep): exact re-check of the 3^2.4.3.4 lower certificate from its own data, own code.
(1) congruence completeness of rows vs heights h=y from the .lat (period N), (2) own renewal in Fractions,
(3) file V vector: At v >= v exactly, (4) exact 1/x_c, (5) separation vs the k=17 upper rational."""
import sys
from fractions import Fraction as F
cert, lat = sys.argv[1], sys.argv[2]
tok = open(lat).read().split(); N, V = int(tok[0]), int(tok[1]); p = 2; ry = []
for c in range(V):
    x, y, d = int(tok[p]), int(tok[p+1]), int(tok[p+2]); ry.append(y % N); p += 3 + 2*d
xc = None; B = {}; LO = {}; vv = {}
for line in open(cert):
    t = line.split()
    if not t: continue
    if t[0] == 'XC': xc = F(float.fromhex(t[1]))
    elif t[0] == 'CERT': B[(int(t[1]), int(t[2]), int(t[3]))] = [F(float.fromhex(z)) for z in t[4:8]]
    elif t[0] == 'LOW': LO[(int(t[1]), int(t[2]), int(t[3]))] = F(float.fromhex(t[4]))
    elif t[0] == 'V': vv[int(t[1])] = F(t[2])
Wmax = max(W for (_, W, _) in LO); cls = list(range(V))
exp = {(i, W, j) for i in cls for j in cls for W in range(1, Wmax + 1) if (ry[i] + W - ry[j]) % N == 0}
have = set(B) | set(LO)
print("classes", V, "N", N, "height residues", ry, "Wmax", Wmax)
print("congruence-allowed triples", len(exp), "present", len(have), "missing", sorted(exp - have), "unexpected", sorted(have - exp))
assert all(W < Wmax for (_, W, _) in B) and all(W == Wmax for (_, W, _) in LO)
Blo = {}; Bhi = {}
for k, (plo, phi, chi, th) in B.items():
    assert 0 <= plo <= phi and chi >= 0 and 0 <= th < 1
    Blo[k] = plo; Bhi[k] = phi + chi * th / (1 - th)
for k, plo in LO.items(): Blo[k] = plo
Z = F(0); Alo = {}; Ahi = {}
for W in range(1, Wmax + 1):
    for i in cls:
        for j in cls:
            lo = Blo.get((i, W, j), Z); hi = Bhi.get((i, W, j), Z)
            for W1 in range(1, W):
                for k in cls:
                    lo -= Ahi[(i, W1, k)] * Bhi.get((k, W - W1, j), Z)
                    hi -= max(Alo[(i, W1, k)], Z) * Blo.get((k, W - W1, j), Z)
            Alo[(i, W, j)] = lo; Ahi[(i, W, j)] = hi
At = [[sum(max(Alo[(i, W, j)], Z) for W in range(1, Wmax + 1)) for j in cls] for i in cls]
v = [vv[c] for c in cls]
Av = [sum(At[i][j] * v[j] for j in cls) for i in cls]
ok = all(z > 0 for z in v) and all(Av[i] >= v[i] for i in cls)
print("file V vector positive and At^lo v >= v exactly:", ok, " min ratio", float(min(Av[i] / v[i] for i in cls)))
lower = 1 / xc
print("x_c =", xc, " 1/x_c =", lower, "=", "%.15f" % float(lower))
print("1/x_c == 4503599627370496/1345184928574023:", lower == F(4503599627370496, 1345184928574023))
if len(sys.argv) > 3:
    up = F(sys.argv[3])
    print("upper", up, "=", "%.15f" % float(up))
    print("upper < lower:", up < lower, " margin lower-upper =", lower - up, "=", "%.6e" % float(lower - up))
    print("relative margin", "%.4e" % float((lower - up) / lower))
