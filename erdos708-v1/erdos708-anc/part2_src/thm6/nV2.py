# least n with all side conditions of Prop V'' (exact Fractions, M = C n^2); checks monotonicity up to 50*n.
import sys
from fractions import Fraction as F
sys.argv=[sys.argv[0]]
exec(open('refcheck7.py').read().split('def ok(')[0])
for Cs in ['1.6','32/21','1.5','1.4375','1.4','1.375','1.35','1.34','1.335']:
    Cf=F(Cs); n=8
    while not sideV2(Cf,n): n+=1
    mono=all(sideV2(Cf,m) for m in range(n,50*n+1))
    print("C",Cs,"least n with Prop V'' side conditions:",n,"(all n in [n,50n] pass:",mono,")")
