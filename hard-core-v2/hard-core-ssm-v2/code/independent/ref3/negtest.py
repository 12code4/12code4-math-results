import sys
sys.argv=['x']
import node_iv as N
from fractions import Fraction as Fr
lam=Fr(29,20); q=Fr(69,40)
print(N.prove_mode0(lam,q,298285201625), N.prove_mode0(lam,q,298285201626))
# true 2^40*xi: 2:328729428997.047 3:335339934313.353 4:335697427672.544
for j,tr in [(1,328729428997.047),(2,335339934313.353),(3,335697427672.544),(4,335697427672.544)]:
    for off in (-30, +300):
        P=int(tr)+off
        print(j, off, N.prove_mode_j(lam,q,j,P))
