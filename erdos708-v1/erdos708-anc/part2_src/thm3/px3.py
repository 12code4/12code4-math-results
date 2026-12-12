# Exploration only: conclusion of Prop X'' for C<=2 (hypotheses NOT assumed). Records min of |U|-min(k,sum(L-s+1)).
import sys, random
from fractions import Fraction as F
import px2
from px2 import *
def never(C,T,s,e): return False
px2.hyp=never
rnd=random.Random(13); spf=spf_sieve(10**5)
for C in [F(2),F(3,2),F(5,4),F(1)]:
    px2.run(C,F(2),[12,16,20,30,40,60,100,150],rnd,spf,nrand=30)
