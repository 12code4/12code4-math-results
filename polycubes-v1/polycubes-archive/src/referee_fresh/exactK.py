"""Fresh referee: exact F_d(W,q)/(Wq) at W=s+9/2 s^2, q=1+s+7/2 s^2-10 s^3, s=1/(2d), d=2..12.
K = 2d(Lambda-(2d-3)e)/e evaluated with arb (rigorous upper bound). Also K_d of Table 1 from 1/x_d."""
import json, sys
from fractions import Fraction as Fr
from flint import arb, ctx, fmpq
from certs import F
ctx.prec = 200
e = arb(1).exp()
data = {c["d"]: c for c in json.load(open(sys.argv[1]))}
paper_thm2 = [3.8522, 3.7745, 3.5686, 3.3739, 3.2128, 3.0831, 2.9787, 2.8939, 2.8241, 2.7661, 2.7173]
paper_tab = [2.9189, 2.8055, 2.6881, 2.6026, 2.5409, 2.4951, 2.4601, 2.4325, 2.4103, 2.3920, 2.3767]
paper_bs = [5.9366,11.1231,16.4764,21.8713,27.2828,32.7027,38.1274,43.5550,48.9846,54.4156,59.8477]
for i, d in enumerate(range(2, 13)):
    s = Fr(1, 2*d); W = s + Fr(9,2)*s*s; q = 1 + s + Fr(7,2)*s*s - 10*s**3
    Lam = F(d-1, 0, W, q) / (W*q)
    K = 2*d*(arb(fmpq(Lam.numerator, Lam.denominator)) - (2*d-3)*e)/e
    thr = Fr(53,24) + Fr(15, 2*d)
    x = Fr(data[d]["x"]); Kc = 2*d*(arb(fmpq(x.denominator, x.numerator)) - (2*d-3)*e)/e
    bs = (2*d-2)*e + arb(1)/(2*d-2)
    print(f"d={d:2d} K_uniform={K.mid().str(8, radius=False)} (paper <= {paper_thm2[i]}, ok={bool(K < paper_thm2[i])}) margin vs 53/24+15/2d = {float(thr)-float(K.mid()):.4f} | "
          f"K_cert={Kc.mid().str(6,radius=False)} (paper {paper_tab[i]}, ok={bool(Kc < paper_tab[i])}) <=3:{bool(Kc<3)} | BS={bs.mid().str(7,radius=False)} (paper {paper_bs[i]})")
