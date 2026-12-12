from fractions import Fraction as F
import pickle
L45=F(840235694507489596595987443,16306291225441820)
U44=F(26309314056904616708946811,40905110766239640)
UB =F(2592741767721056281085680069,25526287431745664)
print("stated: L45=%.6f U44=%.9f UB=%.6f"%(L45,U44,UB))
D=F(25206840295,10**10); eps=F(1,10**10)
ok=lambda D,l45,u44,ub: D**20*u44**10*ub <= l45**10
print("stated fractions: D holds:",ok(D,L45,U44,UB)," D+1e-10 holds:",ok(D+eps,L45,U44,UB))
# my own certified brackets
lo44,hi44=pickle.load(open('v44.bin.cw.pkl','rb')); lo45,hi45=pickle.load(open('v45.bin.cw.pkl','rb')); loB,hiB=pickle.load(open('vB.bin.cw.pkl','rb'))
print("consistency (stated within my rigorous brackets, i.e. not contradicted):")
print("  L45 <= my hi45:",L45<=hi45, "  L45 - my lo45 = %.3e"%float(L45-lo45))
print("  U44 >= my lo44:",U44>=lo44, "  U44 - my hi44 = %.3e"%float(U44-hi44))
print("  UB  >= my loB :",UB>=loB,  "  UB - my hiB = %.3e"%float(UB-hiB))
print("my own certified inputs: D holds:",ok(D,lo45,hi44,hiB)," D+1e-10:",ok(D+eps,lo45,hi44,hiB))
import math
val=lambda l45,u44,ub: math.exp(0.5*(math.log(l45/u44)-0.1*math.log(ub)))
print("bound from stated fractions (float): %.12f"%val(float(L45),float(U44),float(UB)))
print("bound from my brackets (float):     %.12f"%val(float(lo45),float(hi44),float(hiB)))
# bisection for exact max D (10 decimals) with my inputs
lo,hi=F(25206840000,10**10),F(25206841000,10**10)
for _ in range(40):
    m=(lo+hi)/2
    if ok(m,lo45,hi44,hiB): lo=m
    else: hi=m
print("my certified sup D ~ %.13f"%float(lo))
