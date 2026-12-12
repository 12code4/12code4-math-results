# Per-d optimum of the simplified bound (Entry 1 theorem): golden-section search over W, with q on the boundary of the
# monotonicity condition W q^(-mu) >= q-1.  Floats (mpmath, 40 digits): heuristic numbers only.  Replaces the coarse grid of simp.py.
# Usage: python3 simp_opt.py
import mpmath as mp
mp.mp.dps=40
E=mp.e
def Fd(d,W,q):
    # exact F_d = sum_j c_j W^j q^{-C(j,2)}
    c=[mp.mpf(1),q]
    def mul(a,b):
        r=[mp.mpf(0)]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b): r[i+j]+=x*y
        return r
    base=[mp.mpf(1),mp.mpf(2),q]; e=d-1; p=[mp.mpf(1)]
    while e:
        if e&1: p=mul(p,base)
        e>>=1
        if e: base=mul(base,base)
    c=mul(c,p)
    return sum(cj*W**j*q**(-mp.mpf(j*(j-1))/2) for j,cj in enumerate(c))
def mu(d,W,q): return q*W/(1+q*W)+(d-1)*2*W*(1+q*W)/(1+2*W+q*W*W)
def slack(d,W,q): return W*q**(-mu(d,W,q))-(q-1)
def K(d,W,q): 
    lam=Fd(d,W,q)/(W*q)
    return (lam-(2*d-3)*E)*2*d/E
def qmax(d,W):
    lo,hi=mp.mpf(1),mp.mpf(2)
    for _ in range(80):
        m=(lo+hi)/2
        if slack(d,W,m)>=0: lo=m
        else: hi=m
    return lo
def best(d):
    # golden search over w
    f=lambda w: K(d,w/(2*d),qmax(d,w/(2*d)))
    a,b=mp.mpf('0.8'),mp.mpf('2.5'); g=(mp.sqrt(5)-1)/2
    c,e=b-g*(b-a),a+g*(b-a); fc,fe=f(c),f(e)
    for _ in range(45):
        if fc<fe: b,e,fe=e,c,fc; c=b-g*(b-a); fc=f(c)
        else: a,c,fc=c,e,fe; e=a+g*(b-a); fe=f(e)
    w=(a+b)/2; W=w/(2*d); q=qmax(d,W)
    return f(w),w,q
if __name__=="__main__":
    for d in [2,3,4,5,6,7,8,10,12,16,20,24,32,48,64,128,256]:
        k,w,q=best(d); s=mp.mpf(1)/(2*d)
        print(d, "K*=",mp.nstr(k,7),"a=(w-1)/s=",mp.nstr((w-1)/s,6),"(q-1)/s=",mp.nstr((q-1)/s,7),"b=",mp.nstr((q-1-s)/s**2,6))
