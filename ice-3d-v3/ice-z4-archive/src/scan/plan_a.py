import sys, math
from lat import hnf_list, minl1, sweep_cost
from canon import canon
import gen
def best_members(n):
    cl={}
    for B in hnf_list(n):
        if minl1(B)<3: continue
        C=canon(B)
        nn,D,E=gen.make([list(r) for r in B])
        # estimator uses sites order; gen orders edges by site order -> same
        mx,tot=sweep_cost(nn,[tuple(e) for e in E],list(range(nn)))
        if C not in cl or mx<cl[C][0]: cl[C]=(mx,tot,B)
    return cl
if __name__=="__main__":
    for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
        cl=best_members(n)
        for C,(mx,tot,B) in sorted(cl.items(), key=lambda x:x[1][0]):
            print(n, "log2peak %.1f log2work %.1f"%(mx,math.log2(tot)), "class",C,"use",B, flush=True)
