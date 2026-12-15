#!/usr/bin/env python3
"""Rigorous upper-bound tables for the two one-dimensional functions of the
dual bound (independent checker; written from notes/sup-potential-z3.md only).

  h(u) = sqrt(1 - e^{-u}),  L = log(1+lam)   (u in [0, L]  <=>  t in [0, G(lam)])
  H(r) = max_{u in [0,L]} (h(u) - r u)                       (convex, nonincreasing in r)
  g(U) = sqrt(G(lam e^{-U})),  G(F) = F/(1+F)
  Gam(c) = sup_{U >= 0} g(U) (U + c)                         (convex, nondecreasing in c)

Output (little-endian doubles), file tab_<p>_<q>.bin:
  header: 8 doubles  [lam_hi, sqrtG_up, L_lo, RH, NH, CG, NG, reserved]
  HT[0..NH]   upper bounds of H(j * 2^-13), j = 0..NH  (NH = RH * 2^13)
  GT[0..NG]   upper bounds of Gam(j * 2^-16), j = 0..NG, with NG*2^-16 >= 2(1+lam)
Every entry is the upper endpoint of an arb (ball) enclosure, converted to a
double rounded UP (checked by an exact comparison).  The checker then makes the
tables monotone (which keeps them upper bounds) and interpolates by chords,
which is an upper bound because both functions are convex.

Facts used (proved in the report):
 * h is concave and increasing on [0, inf); h'(u) = y / (2 sqrt(1-y)), y = e^{-u}.
   h'(u) = r  <=>  y = 2r/(sqrt(r^2+1)+r)  (root in (0,1) of y^2 + 4r^2 y - 4r^2 = 0).
 * sup_{u >= 0}(h(u) - r u) = sqrt(1-y*) + r log y*  >= H(r) always (larger domain);
   if y* <= 1/(1+lam) (i.e. u* >= L) the constrained max is at u = L, so
   H(r) = sqrt(G(lam)) - r L exactly.  Using the unconstrained value when the ball
   for y* straddles 1/(1+lam) is therefore still an upper bound.
 * log(g(U)(U+c)) is strictly concave in U ((log g)'' = -lam e^{-U} / (2 (1+lam e^{-U})^2) < 0),
   with derivative 1/(U+c) - 1/(2(1+lam e^{-U})).  So its maximiser U* is the unique root
   of S(U) = U + c - 2 - 2 lam e^{-U} (S increasing) if S(0) < 0, else U* = 0 and
   Gam(c) = g(0) c = sqrt(G(lam)) c.  If S(a) < 0 < S(b) rigorously then
   U* in [a, b] and Gam(c) = g(U*)(U*+c) <= g(a)(b+c) since g is decreasing.
"""
import sys, math, struct
from flint import arb, ctx

ctx.prec = 160

def up(x):
    """double >= every point of the arb ball x."""
    f = float(x.mid() + x.rad())
    while not (arb(f) >= x):
        f = math.nextafter(f, math.inf)
    return f

def down(x):
    f = float(x.mid() - x.rad())
    while not (arb(f) <= x):
        f = math.nextafter(f, -math.inf)
    return f

def main():
    p, q = int(sys.argv[1]), int(sys.argv[2])
    out = sys.argv[3]
    lam = arb(p) / q
    G = lam / (1 + lam)
    sqrtG = G.sqrt()
    L = (1 + lam).log()
    yL = 1 / (1 + lam)
    SH = 13; RH = 128; NH = RH << SH
    SG = 16
    clin = 2 * (1 + lam)
    NG = int(math.ceil(float(clin.mid()) * (1 << SG))) + 2
    assert arb(NG) / (1 << SG) > clin
    lamf = float(p) / q

    HT = []
    for j in range(NH + 1):
        r = arb(j) / (1 << SH)
        if j == 0:
            val = sqrtG
        else:
            y = 2 * r / ((r * r + 1).sqrt() + r)
            if y < yL:          # certainly clipped: max at u = L, exact formula
                val = sqrtG - r * L
            else:               # unconstrained max: exact if y >= yL, upper bound otherwise
                val = (1 - y).sqrt() + r * y.log()
        HT.append(up(val))

    GT = []
    def gfun(U):
        F = lam * (-U).exp()
        return (F / (1 + F)).sqrt()
    def S(U, c):
        return U + c - 2 - 2 * lam * (-U).exp()
    for j in range(NG + 1):
        c = arb(j) / (1 << SG)
        if S(arb(0), c) >= 0:
            val = sqrtG * c
        else:
            # float Newton for U*
            cf = j / float(1 << SG)
            U = max(0.0, 2.0 - cf)
            for _ in range(60):
                s = U + cf - 2 - 2 * lamf * math.exp(-U)
                ds = 1 + 2 * lamf * math.exp(-U)
                U2 = U - s / ds
                if U2 < 0: U2 = 0.0
                if abs(U2 - U) < 1e-17: U = U2; break
                U = U2
            eps = 1e-13
            while True:
                a = max(0.0, U - eps); b = U + eps
                Sa_ok = (a == 0.0 and S(arb(0), c) < 0) or S(arb(a), c) < 0
                if Sa_ok and S(arb(b), c) > 0:
                    break
                eps *= 4
                assert eps < 1
            val = gfun(arb(a)) * (arb(b) + c)
        GT.append(up(val))

    hdr = [up(lam), up(sqrtG), down(L), float(RH), float(NH), float(1 << SG), float(NG), 0.0]
    with open(out, "wb") as f:
        f.write(struct.pack("<8d", *hdr))
        f.write(struct.pack("<%dd" % len(HT), *HT))
        f.write(struct.pack("<%dd" % len(GT), *GT))
    print("wrote", out, "NH", NH, "NG", NG, "H(0)", HT[0], "Gam(0)", GT[0], "Gam(end)", GT[-1])

if __name__ == "__main__":
    main()
