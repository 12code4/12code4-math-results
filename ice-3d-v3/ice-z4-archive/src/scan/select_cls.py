import sys
from lat import hnf_list, minl1
from canon import canon
from proxy import theta
for n in range(int(sys.argv[1]), int(sys.argv[2])+1):
    cl={}
    for B in hnf_list(n):
        if minl1(B)<3: continue
        C=canon(B)
        if C not in cl: cl[C]=B
    ranked=sorted(cl.items(), key=lambda kv: theta(kv[0],6))
    for C,B in ranked[:int(sys.argv[3])]:
        print(n, theta(C,6), C, flush=True)
