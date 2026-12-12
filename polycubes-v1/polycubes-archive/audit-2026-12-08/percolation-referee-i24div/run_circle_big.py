from site_thmA_circle import circle
from flint import fmpq
import sys, time
for C,beta in ((fmpq(9,5),fmpq(2)),(fmpq(6,5),fmpq(5,2))):
    Phi2=fmpq(65,12)-fmpq(5,2)*beta+beta*beta/2-2*C
    t=time.time(); M=circle(C,beta,fmpq(1,40),int(sys.argv[1]),Phi2)
    print(C,beta,"M <=",M.upper(),"; need d with 1/(2d) < -Phi2/M =", (-Phi2/M.upper()).str(6), "(%.0fs)"%(time.time()-t), flush=True)
