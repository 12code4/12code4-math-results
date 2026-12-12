# hall11: n0 of the X5 / XV5 parts of Theorem 7 at C = 1 (table9.py's slack functions imported read-only)
import sys; sys.path.insert(0,'../thm7')
import table9 as t9
from decimal import Decimal as D
def okX(C,n,B,marg): return t9.findT(t9.slack_X,C,n,B,marg)
def okXV(C,n,B,marg): return t9.findT(t9.slack_XV,C,n,B,marg)
def n0(f,C,B,marg):
    hi=8
    while f(C,hi,B,marg) is None: hi*=2
    lo=hi//2
    while hi-lo>1:
        mid=(lo+hi)//2
        if f(C,mid,B,marg) is not None: hi=mid
        else: lo=mid
    return hi
if __name__=="__main__":
    for Cs in sys.argv[1].split(','):
        nx=n0(okX,float(Cs),t9.FL,1e-9); nv=n0(okXV,float(Cs),t9.FL,1e-9)
        print(Cs,"float n0 X",nx,"XV",nv,flush=True)
def settle(Cs):
    Cd=D(Cs); res={}
    for name,f in (('X',okX),('XV',okXV)):
        nf=n0(f,float(Cs),t9.FL,1e-9)
        while f(Cd,nf-1,t9.DC,0) is not None: nf-=1
        assert f(Cd,nf,t9.DC,0) is not None
        i=f(Cd,nf,t9.DC,0); T=Cd*i/4000
        sl=(t9.slack_X if name=='X' else t9.slack_XV)(Cd,T,nf,t9.DC)
        spots=(nf+1,nf+2,nf+7,2*nf,3*nf+1,10*nf,97*nf+3,1000*nf)
        mono=all((t9.slack_X if name=='X' else t9.slack_XV)(Cd,T,m,t9.DC)>0 for m in spots)
        res[name]=(nf,i,float(T),float(sl),mono)
    return res
